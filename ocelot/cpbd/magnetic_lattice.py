from __future__ import annotations

from ocelot.cpbd import beam
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.elements.element import Element
from ocelot.cpbd.elements.marker import Marker
from ocelot.cpbd.elements.magnet import Magnet
from ocelot.cpbd.elements.drift import Drift
from ocelot.cpbd.elements.monitor import Monitor
from ocelot.cpbd.elements.unknown_element import UnknownElement
from ocelot.cpbd.elements.matrix import Matrix
from ocelot.cpbd.observation import Face, Observation, ResolvedObservation, position_key
from ocelot.cpbd.transformations.kick import KickTM
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.cpbd.transformations.transfer_map import TransferMap
from ocelot.cpbd.transformations.transformation import TMTypes, Transformation
from ocelot.cpbd.tm_utils import transfer_maps_mult
from ocelot.common.globals import m_e_GeV

import logging
import re
from collections import defaultdict
from typing import (
    Any, Callable, Generator, Iterable, Iterator, Literal, Mapping, NamedTuple,
    Protocol, Sequence, Tuple, TypeAlias, TypeVar, Union, overload,
)
import numpy as np
from numpy.typing import NDArray

_logger = logging.getLogger(__name__)

# Returned by insert_marker_by_type, insert_markers_by_name,
# insert_markers_by_predicate
MarkersInsertionReturnType = Mapping[Element, Sequence[Tuple[Marker, Marker]]]

_Cell: TypeAlias = Iterable[Union[OpticElement, "_Cell"]]
_Boundary: TypeAlias = OpticElement | Observation | None
_MethodKey = TypeVar("_MethodKey", bound=str | type[OpticElement])
_MethodValue = TypeVar("_MethodValue", bound=type[Transformation] | int)
_FloatArray: TypeAlias = NDArray[np.float64]
_TransferMaps: TypeAlias = tuple[_FloatArray, _FloatArray, _FloatArray]
_TransferHistory: TypeAlias = tuple[list[_FloatArray], list[_FloatArray], list[_FloatArray], list[float]]


class _LegacyMethod(Protocol):
    """Support MethodTM without importing the optics module from the lattice."""

    def to_dict(self) -> dict[str | type[OpticElement], type[Transformation] | int]:
        """Return the global and per-family tracking settings, including nkick."""
        ...


class _SectionBounds(NamedTuple):
    """Elements in ``sequence[begin:end]`` and any cuts through their bodies.

    ``from_centre`` skips the first half of the first element. ``to_centre``
    skips the second half of the last. Equal observations give an empty
    interval with both flags false, including when both refer to a centre.
    """

    begin: int
    end: int
    from_centre: bool
    to_centre: bool


class _MapStep(NamedTuple):
    """One local map in beam coordinates, before composition with earlier maps.

    The map acts as ``offset + linear @ x + quadratic[x, x]``. Edge maps
    have zero length in metres and still count as separate steps.
    """

    offset: _FloatArray
    linear: _FloatArray
    quadratic: _FloatArray
    length: float


def lattice_format_converter(elements):
    """
    :param elements: lattice in the format: [[elem1, center_pos1], [elem2, center_pos2], [elem3, center_pos3], ... ]
    :return: lattice in the format: [elem1, drift1, elem2, drift2, elem3, drift3, ...]
    """
    cell = []
    drift_num = 0
    s_pos = 0.0
    for element in elements:
        element_start = element[1] - element[0].l / 2.0
        if element_start < s_pos - 1.0e-14:  # 1.0e-14 is used as crutch for precision of float
            if element[0].l == 0.0:

                if s_pos - element_start > 1.0e-2:
                    print("************** WARNING! Element " + element[0].id + " was deleted")
                    continue
                element[1] = s_pos
                print("************** WARNING! Element " + element[0].id + " was moved from " + str(element_start) +
                      " to " + str(s_pos))
            else:
                dl = element[0].l / 2.0 - element[1] + s_pos
                if cell[-1].__class__ == Marker and cell[-2].__class__ == Drift and cell[-2].l > dl:
                    cell[-2].l -= dl
                    print("************** WARNING! Element " + cell[-1].id + " was deleted")
                    cell.pop()
                else:
                    print("************** ERROR! Element " + element[0].id + " has bad position (overlapping?)")
                    exit()

        if element_start > s_pos + 1.0e-12:  # 1.0e-12 is used as crutch for precision of float
            drift_num += 1
            drift_l = round(element_start - s_pos, 10)  # round() is used as crutch for precision of float
            drift_eid = 'D_' + str(drift_num)
            cell.append(Drift(l=drift_l, eid=drift_eid))

        cell.append(element[0])
        s_pos = element[1] + element[0].l / 2.0
    return tuple(cell)


def merger(lat, remaining_types=None, remaining_elems=None, init_energy=0.):
    """
    Function to compress the lattice excluding elements by type or by individual elements

    Each merged Matrix stores the source lattice's transfer-map expansion about
    the orbit reached from zero entrance coordinates. The returned lattice keeps
    the tracking methods of the retained elements and the order of each merged map.

    :param lat: MagneticLattice
    :param remaining_types: list, the type of the elements which needed to be untouched
                            others will be "compress" to Matrix element
                            e.g. [Monitor, Quadrupole, Bend, Hcor]
    :param remaining_elems: list of elements (ids (str) or object)
    :param init_energy: initial energy
    :return: New MagneticLattice
    """
    if remaining_elems is None:
        remaining_elems = []
    if remaining_types is None:
        remaining_types = []
    _logger.debug("element numbers before: " + str(len(lat.sequence)))
    lattice_analysis = []
    merged_elems = []
    for elem in lat.sequence:
        if elem.__class__ in remaining_types or elem.id in remaining_elems or elem in remaining_elems:
            lattice_analysis.append(merged_elems)
            merged_elems = []
            lattice_analysis.append([elem])
        else:
            merged_elems.append(elem)
    if len(merged_elems) != 0:
        lattice_analysis.append(merged_elems)

    seq = []
    E = init_energy
    orbit = np.zeros((6, 1))
    for elem_list in lattice_analysis:
        if not elem_list:
            continue
        entrance_orbit = orbit
        orbit, R, T = lat._transfer_maps(elem_list, E, entrance_orbit)
        delta_e = sum(tm.get_delta_e() for elem in elem_list for tm in elem.tms)
        E += delta_e
        if len(elem_list) == 1:
            seq.append(elem_list[0])
        else:
            length = sum(elem.l for elem in elem_list)
            if all(type(elem) in (Marker, Drift, Monitor) for elem in elem_list):
                drift_methods = {type(elem.tms[0]) for elem in elem_list if elem.l}
                if len(drift_methods) <= 1:
                    seq.append(Drift(l=length, tm=next(iter(drift_methods), TransferMap)))
                    continue

            # The section map takes deviations from its entrance orbit.
            # Matrix takes absolute coordinates, so prepend x -> x - orbit_in.
            m = Matrix(l=length, delta_e=delta_e, tm=SecondTM if T.any() else TransferMap)
            m.b, m.r, m.t = transfer_maps_mult(
                -entrance_orbit, np.eye(6), np.zeros((6, 6, 6)), orbit, R, T)
            seq.append(m)

    # Family-wide defaults could change a retained element or discard the
    # quadratic terms of a generated Matrix. Each element already has its map.
    new_lat = MagneticLattice(seq, method={})
    _logger.debug("element numbers after: " + str(len(new_lat.sequence)))
    return new_lat


def flatten(iterable: Iterable[Any]) -> Generator[Any, None, None]:
    """Yield individual elements of a nested beamline in their original order.

    For example, ``list(flatten([(d, q), d]))`` gives ``[d, q, d]``, with both
    placements referring to the original drift. Pass element objects as
    leaves. Strings and self-referencing iterables cause a recursion error.
    """

    def _flatten(iterable: Iterable[Any]) -> Generator[Any, None, None]:
        """Visit nested sequences in beam order and yield individual elements."""
        try:
            for item in iterable:
                try:
                    iter(item)
                except TypeError:
                    yield item
                else:
                    yield from _flatten(item)
        except TypeError:  # If iterable isn't actually iterable, then yield it.
            yield iterable

    try:
        yield from _flatten(iterable)
    except RecursionError:
        raise RecursionError("Maximum recursion reached.  Possibly trying"
                             " to flatten an infinitely nested iterable.")


def _half_element(element: OpticElement) -> OpticElement:
    """Return an independent element for a centre cut in a uniform field.

    This is only needed for a standalone lattice or a list of elements.
    A corrector's angle is integrated over its length and must also be
    halved. A quadrupole's strength is per unit length and stays unchanged.

    Raise ``ValueError`` if shortening the element could introduce an edge,
    reset its field profile or change the RF reference. Such sections can
    still be propagated directly through the original element maps.
    """
    from copy import deepcopy
    from ocelot.cpbd.elements import Hcor, Octupole, Quadrupole, Sextupole, Solenoid, Vcor

    uniform_elements = (Drift, Quadrupole, Sextupole, Octupole, Solenoid, Hcor, Vcor)
    if type(element) not in uniform_elements or element.mag_field is not None:
        raise ValueError(
            f"Cannot represent the centre cut of {type(element).__name__} '{element.id}' "
            "as a standalone half element. Use transfer_maps or first_order_transfer_matrix."
        )
    half = deepcopy(element)
    half.l /= 2
    if isinstance(half, (Hcor, Vcor)):
        half.angle /= 2
    return half


def _remaining_body_map(
    element: OpticElement, centre_energy: float,
) -> tuple[_FloatArray, _FloatArray, float]:
    """Derive the affine map from the centre to just before the exit edge.

    Evaluate the first half and the full body at the same entrance energy
    to preserve the RF phase reference. For affine maps H (first half),
    F (full body) and S (second half), F = S ∘ H gives
    ``R_S @ R_H = R_F`` and ``B_S = B_F - R_S @ B_H``.

    Return the offset, linear matrix and energy in GeV at the body exit.
    Neither edge enters the solve. A singular first half raises ``ValueError``
    because the remaining map cannot be determined uniquely.
    """
    half_body = TransferMap.from_element(element.element, delta_l=element.l / 2)
    full_body = element.get_tm(TMTypes.MAIN, first_order_only=True)
    entrance_energy = centre_energy - half_body.get_delta_e()
    prefix = half_body.get_params(entrance_energy)
    full = full_body.get_params(entrance_energy)
    try:
        linear = np.linalg.solve(prefix.get_rotated_R().T, full.get_rotated_R().T).T
    except np.linalg.LinAlgError as exc:
        raise ValueError(f"Singular entrance-to-centre map for '{element.id}'.") from exc
    offset = full.B - linear @ prefix.B
    return offset, linear, entrance_energy + full_body.get_delta_e()


def _map_steps(
    sequence: Sequence[OpticElement],
    energy: float,
    *,
    from_centre: bool,
    to_centre: bool,
    design: bool,
) -> Iterator[_MapStep]:
    """Yield the maps traversed between the selected faces, in beam order.

    ``energy`` is local to the start of this section in GeV. The two centre
    flags clip the first and last elements of the already selected sequence.
    Each yield corresponds to one edge or body, including zero-length kicks.

    Design transport always uses first-order maps. Polynomial transport uses
    the complete element's B, R and T accessors, or the native SecondTM slice
    for a partial quadratic element. Evaluating a centre never replaces the
    tracking method on the original element.
    """
    zero_tensor = np.zeros((6, 6, 6))
    for i, element in enumerate(sequence):
        second_half = from_centre and i == 0
        first_half = to_centre and i == len(sequence) - 1
        if not design and not (first_half or second_half):
            # Keep the existing public polynomial accessors for complete elements.
            for b, r, t, tm in zip(element.B(energy), element.R(energy), element.T(energy), element.tms):
                yield _MapStep(b, r, t, tm.length)
                energy += tm.get_delta_e()
            continue

        use_second_order = not design and type(element.get_tm(TMTypes.MAIN)) is SecondTM
        # A long defocusing magnet can have an ill-conditioned half-map.
        # Evaluate its field directly instead of factoring the full matrix.
        native_body = isinstance(element.element, Magnet) and not element.has_edge
        if second_half and not (use_second_order or native_body):
            offset, linear, energy = _remaining_body_map(element, energy)
            yield _MapStep(offset, linear, zero_tensor, element.l / 2)
            maps = [tm for tm in element.first_order_tms if tm.tm_type == TMTypes.EXIT]
        elif first_half or second_half:
            half = element.l / 2
            maps = element.get_section_tms(
                half, start_l=half if second_half else 0., first_order_only=not use_second_order,
            )
        else:
            maps = element.first_order_tms

        for tm in maps:
            params = tm.get_params(energy)
            length = tm.length if tm.delta_length is None else tm.delta_length
            tensor = params.get_rotated_T() if use_second_order else zero_tensor
            yield _MapStep(params.B, params.get_rotated_R(), tensor, length)
            energy += tm.get_delta_e()


class MagneticLattice:
    """
    Represents a magnetic lattice, which is a sequence of elements defining a beamline.

    Args:
        sequence: A possibly nested iterable of beamline elements.
        start: First included element or explicit observation. Defaults to
            the entrance of the first element in the flattened sequence.
        stop: Last included element or explicit observation. Defaults to
            the exit of the last element. For example, ``start=q.entrance,
            stop=q.centre`` selects the first half of a uniform quadrupole.
            See ``get_sequence_part`` for the supported centre cuts.
        method (dict, optional): A dictionary specifying the tracking method for the lattice. If no method is provided,
            `TransferMap` is used as the global default for all elements. Specific methods for individual elements
            can also be set. Defaults to `None`.

            Example:
                ```python
                from ocelot import (
                    KickTM, MagneticLattice, Octupole, RungeKuttaTM, SecondTM,
                    TransferMap, Undulator,
                )

                method = {"global": TransferMap} # default first order transfer map
                lat = MagneticLattice(cell, method=method)
                # or
                method = {"global": SecondTM, Octupole: KickTM, Undulator: RungeKuttaTM}
                lat = MagneticLattice(cell, method=method)
                ```

            In this example:
            - Sets `SecondTM` (second order transfer maps) as the global transfer map for all elements.
            - Assigns `KickTM` specifically for `Octupole` elements.
            - Assigns `RungeKuttaTM` specifically for `Undulator` elements.

    Notes:
        - A family-specific method request is treated as explicit and must be declared by that element wrapper.
        - A global method request is treated as permissive: unsupported families fall back silently to their
          element-class default transfer map.
        - For more details, refer to Section 7 of the tutorial:
          [Small Useful Features](https://nbviewer.org/github/ocelot-collab/ocelot/blob/dev/demos/ipython_tutorials/small_useful_features.ipynb).
    """

    # lattice_transfer_map() attaches these coefficients on request.
    B: _FloatArray
    R: _FloatArray
    T: _FloatArray
    T_sym: _FloatArray

    def __init__(
        self,
        sequence: _Cell,
        start: _Boundary = None,
        stop: _Boundary = None,
        method: dict[_MethodKey, _MethodValue] | _LegacyMethod | None = None,
    ) -> None:
        """Flatten a beamline and select a range before configuring its maps.

        Plain boundaries include both elements. An explicit observation
        selects its face in the original sequence. See ``get_sequence_part``
        for the restrictions on standalone half elements. For example,
        ``MagneticLattice(cell, start=q.exit, stop=screen.entrance)`` excludes
        both boundary elements. Pass ``method={}`` to keep existing methods.
        """
        if method is None:
            self.method = {'global': TransferMap}
        elif isinstance(method, dict):
            self.method = method
        else:
            self.method = method.to_dict()

        self.sequence = list(flatten(sequence))
        self.sequence = self.get_sequence_part(start, stop)

        self.update_transfer_maps()
        self._refresh_element_lookup()

    def _refresh_element_lookup(self):
        self._elem_map = {e: e for e in self.sequence}

    def __getitem__(self, el):
        # Let KeyError propagate if not found
        return self._elem_map[el]

    def __iter__(self):
        return iter(self.sequence)

    @property
    def totalLen(self):
        return sum([e.l for e in self.sequence])

    def find_element_indices(self, element: OpticElement | Observation) -> list[int]:
        """Find placements by identity or by an explicit observation selector.

        The same element instance may intentionally occur more than once in a
        lattice. Only an observation constructed with a string matches by ID.
        For example, in ``[d, q, d]``, ``lat.find_element_indices(d)`` returns
        ``[0, 2]`` and ``lat.find_element_indices(d.exit(occurrence=1))``
        returns ``[2]``. An unmatched object returns an empty list. An invalid
        explicit occurrence or absolute index raises ``ValueError``.
        """
        if isinstance(element, Observation) and element.occurrence is not None:
            return [self.resolve_element_index(element)]
        return self._matching_indices(element)

    def _matching_indices(self, element: OpticElement | Observation) -> list[int]:
        """Find all candidate sequence indices before applying an occurrence.

        An integer inside an observation addresses the full sequence. Only a
        string selector requests ID matching. Object references always use
        identity, even when multiple objects carry the same ID.
        """
        selector = element
        if isinstance(element, Observation):
            selector = element.element
            if isinstance(selector, str):
                return [i for i, candidate in enumerate(self.sequence) if candidate.id == selector]
            if isinstance(selector, (int, np.integer)):
                if selector >= len(self.sequence):
                    raise ValueError(f"Observation index {selector} is out of range for {len(self.sequence)} elements.")
                return [int(selector)]
        return [index for index, candidate in enumerate(self.sequence) if candidate is selector]

    def resolve_element_index(self, element: OpticElement | Observation, occurrence: int | None = None) -> int:
        """Resolve an element instance to one unambiguous sequence index.

        Parameters
        ----------
        element
            Element instance to locate by identity, or an observation.
        occurrence
            Zero-based occurrence among matching objects or IDs. If omitted,
            the selector must identify exactly one position.

        Returns
        -------
        int
            Absolute index in the flattened sequence. For example, for
            ``[d, q, d]``, ``lat.resolve_element_index(d, occurrence=1)``
            and ``lat.resolve_element_index(d.exit(occurrence=1))`` both give 2.

        Raises
        ------
        ValueError
            If the element is absent, is ambiguous without ``occurrence``, or
            the requested occurrence does not exist.
        TypeError
            If ``occurrence`` is not an integer or ``None``.
        """

        if isinstance(element, Observation):
            if occurrence is not None and (element.occurrence is not None or
                                           isinstance(element.element, (int, np.integer))):
                raise ValueError("An occurrence or absolute index has already been specified.")
            if element.occurrence is not None:
                occurrence = element.occurrence
        indices = self._matching_indices(element)
        element_id = getattr(element, "id", element)

        if not indices:
            raise ValueError(f"Element '{element_id}' is not present in lattice.sequence.")

        if occurrence is None:
            if len(indices) > 1:
                raise ValueError(
                    f"Element '{element_id}' appears {len(indices)} times in lattice.sequence "
                    f"at indices {indices}. The selector does not identify a unique "
                    "lattice occurrence; pass an occurrence where supported or use distinct "
                    "element instances."
                )
            return indices[0]

        if isinstance(occurrence, bool) or not isinstance(occurrence, (int, np.integer)):
            raise TypeError("occurrence must be a zero-based integer or None")
        if occurrence < 0 or occurrence >= len(indices):
            raise ValueError(
                f"Element '{element_id}' has {len(indices)} occurrence(s) in lattice.sequence; "
                f"occurrence {occurrence} is out of range."
            )
        return indices[int(occurrence)]

    def resolve_observation(
        self, value: OpticElement | Observation, default_face: Face = "exit",
    ) -> ResolvedObservation:
        """Resolve an element or observation to a unique lattice position.

        Parameters
        ----------
        value
            Plain element or explicit face such as ``d.exit(occurrence=1)``.
        default_face
            Face to use for a plain element. An explicit face takes priority.

        Returns
        -------
        tuple of int and str
            Absolute sequence index and face. For a zero-length element the
            centre resolves to the exit. For example, given ``[d, q, d]``,
            ``lat.resolve_observation(d.exit(occurrence=1))`` returns
            ``(2, "exit")``.

        Raises
        ------
        ValueError
            The selector is missing or ambiguous, the face is invalid, or the
            centre of a thick lumped Matrix has no defined interior map.
        """
        index = self.resolve_element_index(value)
        face = value.face if isinstance(value, Observation) else default_face
        if face == "centre":
            element = self.sequence[index]
            if element.l == 0:
                face = "exit"
            elif isinstance(element, Matrix):
                raise ValueError(f"Cannot resolve the centre of thick Matrix '{element.id}' without an interior map.")
        elif face not in ("entrance", "exit"):
            raise ValueError(f"Unknown face {face!r}. Expected entrance, centre or exit.")
        return index, face

    def _resolve_range(
        self, start: _Boundary, stop: _Boundary,
    ) -> tuple[ResolvedObservation, ResolvedObservation]:
        """Return ordered transport endpoints, including bare elements in full.

        Omitted endpoints select the outer lattice boundaries. Compare sequence
        indices and faces so crossing a zero-length lens is a nonempty interval.
        A reversed range raises ``ValueError`` even if both endpoints share s.
        """
        if not self.sequence:
            raise ValueError("No elements in sequence.")
        first: ResolvedObservation = (0, "entrance") if start is None else self.resolve_observation(start, "entrance")
        last: ResolvedObservation = (len(self.sequence) - 1, "exit") if stop is None else self.resolve_observation(stop)
        if position_key(last) < position_key(first):
            s_id = getattr(start, "id", start)
            e_id = getattr(stop, "id", stop)
            raise ValueError(
                f"Invalid range: stop element '{e_id}' appears before start element '{s_id}' "
                f"in the lattice sequence ({first} to {last})."
            )
        return first, last

    def _section_bounds(self, start: _Boundary, stop: _Boundary) -> _SectionBounds:
        """Convert a pair of faces to a Python slice and two optional centre cuts.

        Starting at an exit skips the start element. Stopping at an entrance
        excludes the stop element. A centre keeps the element in the slice,
        with a flag indicating which half to traverse.
        """
        first, last = self._resolve_range(start, stop)
        start_index, start_face = first
        stop_index, stop_face = last
        if first == last:
            return _SectionBounds(start_index, start_index, False, False)
        begin = start_index + 1 if start_face == "exit" else start_index
        end = stop_index if stop_face == "entrance" else stop_index + 1
        return _SectionBounds(begin, end, start_face == "centre", stop_face == "centre")

    def get_sequence_part(self, start: _Boundary, stop: _Boundary) -> list[OpticElement]:
        """Return the selected elements, including both plain endpoints.

        A start at an exit skips that element. A stop at an entrance excludes
        it. A centre cut returns an independent half-length copy for a drift,
        quadrupole, sextupole, octupole, solenoid or corrector with a uniform
        field. Other elements retain their identity. Use ``transfer_maps`` for
        a centre cut that cannot be represented by a standalone element.

        Examples
        --------
        >>> import ocelot as ocl
        >>> d = ocl.Drift(l=2.)
        >>> q = ocl.Quadrupole(l=0.4, k1=1.)
        >>> lat = ocl.MagneticLattice([d, q, d])
        >>> section = lat.get_sequence_part(q.centre, d.entrance(occurrence=1))
        >>> [element.l for element in section]
        [0.2]
        """
        begin, end, from_centre, to_centre = self._section_bounds(start, stop)
        selected = self.sequence[begin:end]
        if from_centre:
            selected[0] = _half_element(selected[0])
        if to_centre:
            selected[-1] = _half_element(selected[-1])
        return selected

    def update_transfer_maps(self) -> MagneticLattice:
        """Apply each configured tracking method and return this lattice.

        A family override takes precedence over the global default. The
        integer ``nkick`` entry configures KickTM and cannot act as a method.
        For example, after changing ``lat.method[Quadrupole]``, call
        ``lat.update_transfer_maps()`` before tracking the new configuration.
        """
        for i, element in enumerate(self.sequence):
            # TODO: This belongs to the Element Undulator
            if element.__class__.__name__ == "Undulator":
                if element.field_file is not None:
                    element.l = element.field_map.l * element.field_map.field_file_rep
                    if element.field_map.units == "mm":
                        element.l = element.l * 0.001

            tm_class_type = self.method.get(element.__class__)
            source = "explicit"
            if not tm_class_type:
                tm_class_type = self.method.get('global')
                source = "global"
            if tm_class_type:
                if isinstance(tm_class_type, int):
                    raise TypeError("A tracking method must be a transformation class.")
                params = {}
                if tm_class_type is KickTM and element._is_declared_tm(KickTM) and "nkick" in self.method:
                    params = {**element._kwargs, "nkick": self.method.get("nkick")}
                element.set_tm(tm_class_type, request_source=source, **params)

            _logger.debug(f"update: {','.join([tm.__class__.__name__ for tm in element.tms])}")
        return self

    def __str__(self):
        line = "LATTICE: length = " + str(self.totalLen) + " m \n"
        for e in self.sequence:
            line += "{0:15} length: {1:5.2f}      id: {2:10}\n".format(e.__class__.__name__, e.l, e.id)
        return line

    def find_indices(self, element):
        """Find index by class type: argument should be a class"""

        return self.find_indices_by_predicate(lambda elem: isinstance(elem, element))

    def find_indices_by_predicate(self, predicate: Callable[[OpticElement], bool]) -> list[int]:
        """Return sequence indices for which the element predicate is true.

        For example, ``lat.find_indices_by_predicate(lambda e: e.l == 0)``
        selects all thin elements, including repeated placements.
        """
        return [index for (index, element) in enumerate(self.sequence) if predicate(element)]

    def find_drifts(self):
        drift_lengs = []
        drifts = []
        for elem in self.sequence:
            if elem.__class__ == Drift:
                elem_l = np.around(elem.l, decimals=6)
                if elem_l not in drift_lengs:
                    drifts.append(elem)
                    drift_lengs.append(elem_l)
        return drifts

    def rem_drifts(self):
        drifts = {}
        for i, elem in enumerate(self.sequence):
            if elem.__class__ == Drift:
                if not (elem.l in drifts.keys()):
                    drifts[elem.l] = elem
                else:
                    self.sequence[i] = drifts[elem.l]

    def save_as_py_file(self, file_name: str, twiss0=None, remove_rep_drifts=True, power_supply=False, **kwargs):
        """
        Saves the lattice to a Python file.

        Args:
            file_name (str): The path and name of the Python file where the lattice will be stored.
            twiss0 (Twiss, optional): A `Twiss` object. If provided, the Twiss parameters will be printed at the
                beginning of the lattice file as the variable ``twiss0``. Defaults to `None`.
            remove_rep_drifts (bool, optional): If `True`, removes repeated drift elements from the lattice.
                Defaults to `True`.
            power_supply (bool, optional): If `True`, writes the power supply IDs into the file. Defaults to `False`.
            **kwargs: Accepts the old keyword ``tws0`` for backward compatibility. Passing both ``twiss0`` and
                ``tws0`` raises a `ValueError`. Any other keyword raises a `TypeError`.

        Returns:
            None
        """
        from ocelot.cpbd.latticeIO import LatticeIO

        twiss0 = LatticeIO._resolve_twiss0_alias(twiss0, kwargs, "save_as_py_file")
        LatticeIO.save_lattice(self, twiss0=twiss0, file_name=file_name, remove_rep_drifts=remove_rep_drifts,
                               power_supply=power_supply)

    def first_order_transfer_matrix(
        self, energy: float, start: _Boundary = None, stop: _Boundary = None,
    ) -> _FloatArray:
        """Return the 6 × 6 first-order design matrix between two positions.

        Parameters
        ----------
        energy
            Reference energy in GeV **at the lattice entrance**, even when
            ``start`` is downstream. The lattice accounts for upstream RF
            energy changes. ``transfer_maps`` takes the energy at ``start``.
        start, stop
            Observations, plain elements, or ``None`` for the outer lattice
            boundaries. A plain start denotes its entrance and a plain stop
            denotes its exit.

        Returns
        -------
        numpy.ndarray
            Matrix acting on columns ordered as (x, px, y, py, tau, p).
            Identical resolved faces give the identity. Passing the same
            plain element twice includes that element in full.
            The matrix follows ordinary Twiss propagation even with SecondTM
            tracking. Use ``transfer_maps`` for feed-down from steering
            inside the selected range.

        Raises
        ------
        ValueError
            A boundary cannot be resolved, the stop precedes the start,
            or a singular partial map prevents starting at a centre.

        Examples
        --------
        >>> import ocelot as ocl
        >>> d = ocl.Drift(l=2.)
        >>> lat = ocl.MagneticLattice([d, d])
        >>> r = lat.first_order_transfer_matrix(
        ...     energy=1., start=d.exit(occurrence=0), stop=d.centre(occurrence=1)
        ... )
        >>> float(r[0, 1])
        1.0
        """
        begin, end, from_centre, to_centre = self._section_bounds(start, stop)
        matrix = np.eye(6)
        if begin == end:
            return matrix
        for element in self.sequence[:begin]:
            for tm in element.first_order_tms:
                energy += tm.get_delta_e()
        if from_centre:
            element = self.sequence[begin]
            energy += TransferMap.from_element(element.element, delta_l=element.l / 2).get_delta_e()
        steps = _map_steps(self.sequence[begin:end], energy, from_centre=from_centre,
                           to_centre=to_centre, design=True)
        for step in steps:
            matrix = step.linear @ matrix
        return matrix

    @overload
    def transfer_maps(
        self, energy: float, output_at_each_step: Literal[False] = False,
        start: _Boundary = None, stop: _Boundary = None,
    ) -> _TransferMaps: ...

    @overload
    def transfer_maps(
        self, energy: float, output_at_each_step: Literal[True],
        start: _Boundary = None, stop: _Boundary = None,
    ) -> _TransferHistory: ...

    @overload
    def transfer_maps(
        self, energy: float, output_at_each_step: bool,
        start: _Boundary = None, stop: _Boundary = None,
    ) -> _TransferMaps | _TransferHistory: ...

    def transfer_maps(
        self, energy: float, output_at_each_step: bool = False,
        start: _Boundary = None, stop: _Boundary = None,
    ) -> _TransferMaps | _TransferHistory:
        """Compose the polynomial transport through a lattice section.

        Parameters
        ----------
        energy
            Reference energy in GeV **at the selected start**. Include any
            upstream energy gain, including the first half of a cavity
            when starting at its centre. For first-order optics using the
            energy at the lattice entrance, use ``first_order_transfer_matrix``.
        output_at_each_step
            Collect cumulative maps after every body and edge, in beam order.
        start, stop
            Explicit faces or plain elements. A plain start means entrance,
            a plain stop means exit. Omitted boundaries select the full line.

        Returns
        -------
        tuple
            By default ``(B, R, T)`` has array shapes (6, 1), (6, 6) and
            (6, 6, 6). B is the output for zero input, R the Jacobian and T
            the quadratic coefficient. Identical resolved faces give zero,
            identity and zero respectively. For example, ``start=q, stop=q``
            includes all of ``q``, while ``start=q.exit, stop=q.exit`` is empty.
            With ``output_at_each_step=True``, return
            four parallel lists ``(Bs, Rs, Ts, s)`` with distances in metres
            from the selected start. Several steps can have the same s.

        Notes
        -----
        SecondTM includes feed-down from offsets generated inside the range.
        Other methods expose first-order design maps here. A partial quadratic
        map describes the requested slice. Composing truncated slices can
        differ from applying a single full nonlinear map. To linearize the
        active tracker about a trajectory, use ``twiss(..., reference_orbit=particle)``.

        Examples
        --------
        >>> import ocelot as ocl
        >>> q = ocl.Quadrupole(l=0.4, k1=1.2)
        >>> d = ocl.Drift(l=1.)
        >>> lat = ocl.MagneticLattice([q, d])
        >>> B, R, T = lat.transfer_maps(energy=1., start=q.exit, stop=d.centre)
        >>> R.shape
        (6, 6)
        >>> Bs, Rs, Ts, s = lat.transfer_maps(1., True, q.centre, d.exit)
        >>> s
        [0.2, 1.2]
        """
        begin, end, from_centre, to_centre = self._section_bounds(start, stop)
        return self._transfer_maps(self.sequence[begin:end], energy, np.zeros((6, 1)), output_at_each_step,
                                   from_centre=from_centre, to_centre=to_centre)

    @staticmethod
    def _transfer_maps(
        sequence: Sequence[OpticElement],
        energy: float,
        entrance_orbit: _FloatArray,
        output_at_each_step: bool = False,
        *,
        from_centre: bool = False,
        to_centre: bool = False,
    ) -> _TransferMaps | _TransferHistory:
        """Expand exit coordinates in deviations from a chosen entrance orbit.

        The public calculation starts with a zero (6, 1) column. Lattice
        merging supplies the incoming offset from earlier maps. Composition
        evaluates each downstream Jacobian at the current orbit, preserving
        second-order feed-down. Energy is local to the start in GeV, and
        cumulative distances in metres start at zero for this section.
        """
        Ra = np.eye(6)
        Ta = np.zeros((6, 6, 6))
        Ba = entrance_orbit
        Bs, Rs, Ts, S = [], [], [], []
        s_pos = 0.
        steps = _map_steps(sequence, energy, from_centre=from_centre, to_centre=to_centre, design=False)
        for step in steps:
            Ba, Ra, Ta = transfer_maps_mult(Ba, Ra, Ta, step.offset, step.linear, step.quadratic)
            if output_at_each_step:
                Bs.append(Ba)
                Rs.append(Ra)
                Ts.append(Ta)
                s_pos += step.length
                S.append(s_pos)
        if output_at_each_step:
            return Bs, Rs, Ts, S
        return Ba, Ra, Ta

    def survey(self, X0=0, Y0=0, Z0=0, theta0=0, phi0=0, psi0=0):
        """
        Calculates the 3D survey using the exact MAD-8 recursive vector/matrix method.

        :param X0, Y0, Z0: Initial global coordinates [m].
        :param theta0: Initial azimuth angle [rad].
        :param phi0: Initial elevation angle [rad].
        :param psi0: Initial roll angle [rad].

        :return: (mid_survey_data, end_survey_data)
                 Two lists of dictionaries containing survey data.
                 - mid_survey_data: Calculated at the geometric center of elements (Best for Tables).
                 - end_survey_data: Calculated at the exit of elements (Best for Plotting).
        """
        V = np.array([X0, Y0, Z0])
        S_pos = 0.0

        # Initial Matrices
        M_theta = np.array([[np.cos(theta0), 0, np.sin(theta0)], [0, 1, 0], [-np.sin(theta0), 0, np.cos(theta0)]])
        M_phi = np.array([[1, 0, 0], [0, np.cos(phi0), np.sin(phi0)], [0, -np.sin(phi0), np.cos(phi0)]])
        from ocelot.common.geometry import get_tilt_matrix
        M_psi = get_tilt_matrix(psi0)

        W = M_theta @ M_phi @ M_psi

        mid_survey_data = []
        end_survey_data = []

        # Helper: Now accepts v_start and v_end vectors
        def get_survey_data(w_mat, w_start, v_start, v_end, s_val, el):
            # 1. Scalars for Excel/Pandas
            xpd, ypd, zpd = w_mat[0, 2], w_mat[1, 2], w_mat[2, 2]
            val_phi = np.clip(ypd, -1.0, 1.0)
            phi = np.arcsin(val_phi)
            theta = np.arctan2(xpd, zpd)
            psi_angle = np.arctan2(w_mat[1, 0], w_mat[1, 1])

            length = getattr(el, 'l', 0.0) if el else 0.0
            tilt = getattr(el, 'tilt', 0.0) if el else 0.0

            return {
                # --- Excel/Table Data (Scalars) ---
                "LENGTH": length,
                "TILT": tilt,
                "S": s_val,
                "X": v_end[0], "Y": v_end[1], "Z": v_end[2],  # Current position
                "THETA": theta, "PHI": phi, "PSI": psi_angle,
                "XPD": xpd, "YPD": ypd, "ZPD": zpd,

                # --- Layout/Plotting Data (Vectors/Matrices) ---
                "W": w_mat.copy(),  # end or mid
                "W_start": w_start.copy(),
                "r_start": v_start.copy(),  # Vector [x,y,z] at element start
                "r_end": v_end.copy(),  # Vector [x,y,z] at element end

                "element": el
            }

        # Add Start Point
        # Start/End are same for the zero-length marker at 0.0
        start_point_data = get_survey_data(W, W, V, V, S_pos, None)
        mid_survey_data.append(start_point_data)
        end_survey_data.append(start_point_data)

        for elem in self.sequence:
            R_end, S_end, R_mid, S_mid = elem.get_transfer_geometry()

            W_start = W.copy()
            V_start = V.copy()

            # --- 1. MIDPOINT (For Tables) ---
            V_mid_global = V_start + W_start @ R_mid
            W_mid_global = W_start @ S_mid

            L = getattr(elem, 'l', 0.0)
            S_mid_val = S_pos + L / 2.0

            # For midpoint data, 'r_end' is the center, 'r_start' is entry
            mid_survey_data.append(get_survey_data(W_mid_global,W_start, V_start, V_mid_global, S_mid_val, elem))

            # --- 2. ENDPOINT (For Layouts/Connectivity) ---
            V_end_global = V_start + W_start @ R_end
            W_end_global = W_start @ S_end
            S_pos += L

            # For endpoint data, we have the full element segment
            end_survey_data.append(get_survey_data(W_end_global, W_start, V_start, V_end_global, S_pos, elem))

            # Update state
            V = V_end_global
            W = W_end_global

        return mid_survey_data, end_survey_data

    def survey_longlist(
        self,
        X0=0,
        Y0=0,
        Z0=0,
        theta0=0,
        phi0=0,
        chi0=0,
        xpd0=None,
        ypd0=None,
        zpd0=None,
    ):
        """
        Calculates survey and converts angles/coordinates to the 'LongList' engineering convention.

        Mapping:
        - THETA (Azimuth)   -> Becomes PHI (Elevation)
        - PHI (Elevation)   -> Becomes -THETA (-Azimuth)
        - PSI (Roll)        -> Renamed to CHI
        - XPD               -> Becomes YPD (Consistent with angle swap)
        - YPD               -> Becomes -XPD
        """
        if xpd0 is not None and ypd0 is not None and zpd0 is not None:
            val_phi = np.clip(ypd0, -1.0, 1.0)
            phi0 = np.arcsin(val_phi)
            theta0 = np.arctan2(xpd0, zpd0)

        # Convert LongList input angles to MAD-8 convention for survey()
        mad_theta0 = -phi0
        mad_phi0 = theta0
        mad_psi0 = chi0

        # 1. Get the raw physics data (Assuming this returns dicts with 'PSI', 'THETA', 'PHI')
        mid_phys, end_phys = self.survey(X0, Y0, Z0, mad_theta0, mad_phi0, mad_psi0)

        # 2. Define the transformation logic
        def to_longlist_convention(data_list):
            new_list = []
            for item in data_list:
                # Shallow copy to protect original data
                new_item = item.copy()

                # --- 1. Rename PSI to CHI ---
                # .pop('PSI') gets the value AND removes 'PSI' from new_item
                # This ensures you don't have duplicate keys.
                new_item['CHI'] = new_item.pop('PSI', 0.0)

                # --- 2. Swap Angles ---
                mad_theta = item['THETA']
                mad_phi = item['PHI']

                new_item['THETA'] = mad_phi
                new_item['PHI'] = -mad_theta

                # --- 3. Swap Direction Cosines (Consistency) ---
                # If we swap angles, we must swap the unit vectors too.
                # If Theta -> Phi (X -> Y), then XPD -> YPD.
                # If Phi -> -Theta (Y -> -X), then YPD -> -XPD.
                mad_xpd = item['XPD']
                mad_ypd = item['YPD']

                new_item['XPD'] = mad_ypd
                new_item['YPD'] = -mad_xpd

                new_list.append(new_item)
            return new_list

        return to_longlist_convention(mid_phys), to_longlist_convention(end_phys)


    def print_sequence(self, start: _Boundary = None, stop: _Boundary = None) -> list[str]:
        """Return a table of element IDs, traversed lengths and local positions.

        Distances are in metres from the chosen start. The first string is
        the header. Each subsequent row describes one traversed element.
        For example, ``lat.print_sequence(start=q.centre, stop=b.exit)``
        shows half of the quadrupole and the complete bend.
        """
        begin, end, from_centre, to_centre = self._section_bounds(start, stop)
        lines = ["{:<17} {:<15} {:<10} {:<10}".format('id', 'length', 'start', 'end') ]
        s = 0.
        for i in range(begin, end):
            elem = self.sequence[i]
            partial = (i == begin and from_centre) or (i == end - 1 and to_centre)
            length = elem.l / 2 if partial else elem.l
            line = "{:<17} {:<15} {:<10} {:<10}".format(elem.id, np.round(length, 4), np.round(s, 4), np.round(s + length, 4))
            s += length
            lines.append(line)
        return lines

    def periodic_twiss(
        self,
        tws: beam.Twiss | None = None,
        *,
        reference_orbit: beam.Particle | Literal["closed"] | None = None,
    ) -> beam.Twiss:
        """Return one matched Twiss object at the lattice entrance.

        By default the one-turn design matrix must have uncoupled transverse
        planes. Pass ``reference_orbit="closed"`` or a particle starting guess
        to match about a fixed-momentum transverse closed orbit. The optional
        ``tws`` supplies energy [GeV] and emittances [m rad].

        For samples over the full turn, use :func:`ocelot.cpbd.optics.periodic_twiss`.
        """
        if reference_orbit is not None:
            from ocelot.cpbd.orbit_optics import closed_orbit_optics

            return closed_orbit_optics(self, tws, reference_orbit)[0]

        from ocelot.cpbd.optics import _periodic_twiss_from_matrix

        tws = beam.Twiss(tws)
        # Match the same design maps used by twiss(). The quadratic lattice
        # map can include sextupole feed-down along a displaced trajectory.
        transverse = np.eye(4)
        dispersion = np.eye(4, 5)  # [A | b] in D_out = A D_in + b
        energy = tws.E
        for elem in self.sequence:
            for tm in elem.first_order_tms:
                R = tm.get_params(energy).get_rotated_R()
                delta_e = tm.get_delta_e()
                transverse = R[:4, :4] @ transverse
                dispersion = beam.Twiss._design_dispersion_block(R, delta_e) @ dispersion
                dispersion[:, 4] += R[:4, 5]
                energy += delta_e
        return _periodic_twiss_from_matrix(tws, transverse, dispersion)


def merge_drifts(cell):
    """
    Merge neighboring Drifts in one Drift

    :param cell: list of element
    :return: new list of elements
    """
    new_cell = []
    L = 0.
    for elem in cell:

        if elem.__class__ in [Drift, UnknownElement]:
            L += elem.l
        else:
            if L != 0:
                new_elem = Drift(l=L)
                new_cell.append(new_elem)
            new_cell.append(elem)
            L = 0.
    if L != 0:
        new_cell.append(Drift(l=L))
    print("Merge drift -> Element numbers: before -> after: ", len(cell), "->", len(new_cell))
    return new_cell


def exclude_zero_length_element(cell, elem_type=[UnknownElement, Marker], except_elems=[]):
    """
    Exclude zero length elements some types in elem_type

    :param cell: list, sequence of elements
    :param elem_type: list, types of Elements which should be excluded
    :param except_elems: list, except elements
    :return: list, new sequence of elements
    """
    new_cell = []
    for elem in cell:
        if elem.__class__ in elem_type and elem.l == 0 and elem not in except_elems:
            continue
        new_cell.append(elem)
    print("Exclude elements -> Element numbers: before -> after: ", len(cell), "->", len(new_cell))
    return new_cell


def insert_markers_by_name(sequence, string: str, regex=False,
                           before=True, after=True) -> MarkersInsertionReturnType:
    """Insert markers either side of elements in the magnetic lattice, selected
    based on the element name (either equality or with a regular expression).
    By default markers are placed either side of the matched elements.

    :param string: Element string or regex string (with regex=True) to select
    elements to wrap with markers.
    :param regex: Whether to interpret argument `string` as a regex or not.  If
    not, then `string` is checked for equality against the element name.
    :param: Place a marker before each matched element.
    :param: Place a marker after each matched element.
    :return: Dictionary of element instances to list of (marker_start,
    marker_end pairs, like
    {element_instance: [(start1, start2), ... (startn, endn)]}.

    """
    if regex:
        def fre(ele):
            return bool(re.match(string, ele.id))

        return insert_markers_by_predicate(sequence, fre)

    def f(ele):
        return ele.id == string

    return insert_markers_by_predicate(sequence, f, before=before, after=after)


def insert_markers_by_type(sequence, magnet_type: Element, before=True, after=True
                           ) -> MarkersInsertionReturnType:
    """Insert markers either side of elements in the magnetic lattice, selected
    based on the element
    By default markers are placed either side of the matched elements.

    :param string: Element string or regex string (with regex=True) to select
    elements to wrap with markers.
    :param: Place a marker before each matched element.
    :param: Place a marker after each matched element.
    :return: Dictionary of element instances to list of \
    (marker_start, marker_end pairs)
    """

    def f(ele):
        return isinstance(ele, magnet_type)

    return insert_markers_by_predicate(sequence, f, before=before, after=after)


def insert_markers_by_predicate(sequence, predicate: Callable[[Element], bool],
                                before=True, after=True,
                                before_suffix="_before",
                                after_suffix="_after",
                                matched_slice=None
                                ) -> MarkersInsertionReturnType:
    """Insert markers either side of elements in the magnetic lattice, selected
    based on the the provided predicate function.

    :param predicate: Function on each element to select elements to wrap with
    markers.
    :param: Place a marker before each matched element.
    :param: Place a marker after each matched element.
    :return: Dictionary of element instances to list of \
    (marker_start, marker_end pairs)
    """

    indices = [i for (i, ele) in enumerate(sequence) if predicate(ele)]
    out_dict = defaultdict(list)
    for i in reversed(indices):
        ele = sequence[i]
        marker_before = None
        marker_after = None
        if after:
            marker_id_after = f"{ele.id}{after_suffix}"
            marker_after = Marker(marker_id_after)
            sequence.insert(i + 1, marker_after)
        if before:
            marker_id_before = f"{ele.id}{before_suffix}"
            marker_before = Marker(marker_id_before)
            sequence.insert(i, marker_before)

        out_dict[ele].append((marker_before, marker_after))

    return dict(out_dict)
