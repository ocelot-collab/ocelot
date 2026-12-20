"""References to ordered positions in a beamline, independent of a lattice."""

from __future__ import annotations

from dataclasses import dataclass, replace
from numbers import Integral
from typing import Literal, TypeAlias

from ocelot.cpbd import elements


Face: TypeAlias = Literal["entrance", "centre", "exit"]
ResolvedObservation: TypeAlias = tuple[int, Face]
_FACES: tuple[Face, ...] = ("entrance", "centre", "exit")


@dataclass(frozen=True, slots=True)
class Observation:
    """Identify a transport boundary without storing a position on the element.

    Parameters
    ----------
    element
        An element object (matched by identity), an exact element ID, or a
        zero-based absolute index in the flattened lattice sequence.
    face
        ``"entrance"`` precedes the entrance edge. ``"centre"`` follows half
        of the body. ``"exit"`` follows the exit edge. For a thin element
        the centre coincides with the exit.
    occurrence
        Zero-based position among matches of the object or ID. Omit for a
        unique match. An absolute sequence index already fixes the placement.

    Notes
    -----
    The lattice resolves an observation at calculation time. Missing and
    ambiguous matches raise ``ValueError``. Consecutive thin elements retain
    their sequence order even when their longitudinal coordinates coincide.

    Examples
    --------
    >>> import ocelot as ocl
    >>> d = ocl.Drift(l=1.0, eid="D")
    >>> lat = ocl.MagneticLattice([d, ocl.Marker(), d])
    >>> lat.resolve_observation(d.centre(occurrence=1))
    (2, 'centre')
    >>> lat.resolve_observation(ocl.Observation("D", "centre", occurrence=1))
    (2, 'centre')
    >>> lat.resolve_observation(ocl.Observation(2, "centre"))
    (2, 'centre')
    """

    # The lazy elements facade keeps this hint resolvable at runtime even
    # though OpticElement itself imports Observation for its properties.
    element: elements.OpticElement | str | int
    face: Face
    occurrence: int | None = None

    def __post_init__(self) -> None:
        """Check selector syntax now and defer lattice-dependent bounds to resolution."""
        if self.face not in _FACES:
            raise ValueError(f"Unknown face {self.face!r}. Expected entrance, centre or exit.")
        if isinstance(self.element, bool) or not isinstance(self.element, (str, Integral, elements.OpticElement)):
            raise TypeError("An observation requires an element, ID string or integer sequence index.")
        if isinstance(self.element, Integral):
            if self.element < 0:
                raise ValueError("An observation index must be non-negative.")
            if self.occurrence is not None:
                raise ValueError("An absolute sequence index cannot also specify an occurrence.")
        if self.occurrence is not None:
            if isinstance(self.occurrence, bool) or not isinstance(self.occurrence, Integral):
                raise TypeError("occurrence must be a zero-based integer or None")
            if self.occurrence < 0:
                raise ValueError("occurrence must be non-negative")

    def __call__(self, *, occurrence: int) -> Observation:
        """Return a copy selecting the zero-based match of the object or ID.

        For example, ``d.exit(occurrence=1)`` selects the exit of the second
        placement of the same drift. The original observation stays unchanged.
        """
        return replace(self, occurrence=occurrence)

    @property
    def id(self) -> str:
        """Label for diagnostics, such as ``D[1].exit``. IDs need not be unique."""
        name = getattr(self.element, "id", self.element)
        suffix = "" if self.occurrence is None else f"[{self.occurrence}]"
        return f"{name}{suffix}.{self.face}"


def position_key(position: ResolvedObservation) -> tuple[int, int]:
    """Return a sort key for a resolved (sequence index, face) pair.

    The sequence index orders co-located elements. Within one element the
    entrance precedes the centre and the exit. Call ``resolve_observation``
    first so a zero-length element's centre and exit compare equal.
    """
    index, face = position
    return index, _FACES.index(face)
