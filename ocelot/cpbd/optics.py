__author__ = 'Sergey'


from copy import deepcopy
import pandas as pd
from typing import Callable, Iterable, Literal, TypeAlias, TypeVar
import numpy as np
import logging

from ocelot.cpbd.transformations.transfer_map import TransferMap

from ocelot.cpbd.tm_utils import SecondOrderMult
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.cpbd.beam import Particle, Twiss, twiss_iterable_to_df
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.observation import Face, Observation, ResolvedObservation

logger = logging.getLogger(__name__)

class _CoupledDesignOpticsError(ValueError):
    """A pair of independent transverse ellipses cannot match this one-turn map."""


class UnstableLatticeError(RuntimeError):
    """Raised when a lattice has no strictly stable periodic Twiss solution."""

    def __init__(self, cos_mu_x: float, cos_mu_y: float, *, detail: str | None = None) -> None:
        self.cos_mu_x = cos_mu_x
        self.cos_mu_y = cos_mu_y
        unstable_planes = []
        for plane, cos_mu in (("x", cos_mu_x), ("y", cos_mu_y)):
            if not np.isfinite(cos_mu) or abs(cos_mu) >= 1:
                unstable_planes.append(f"{plane}: |Tr(R)/2|={abs(cos_mu):.6g}")
        if detail is not None:
            super().__init__(f"No strictly stable periodic Twiss solution exists ({detail}).")
            return
        details = ", ".join(unstable_planes)
        super().__init__(
            "No strictly stable periodic Twiss solution exists"
            f" ({details}; each value must be finite and less than 1)."
        )


def lattice_transfer_map(
    lattice: MagneticLattice,
    energy: float,
    start: OpticElement | Observation | None = None,
    stop: OpticElement | Observation | None = None,
) -> np.ndarray:
    """Return the 6 × 6 linear part of the polynomial map over a lattice section.

    Supply ``energy`` in GeV at the selected start. Plain elements select the
    entrance of ``start`` and the exit of ``stop``. Omitted boundaries extend
    the section to the corresponding end of the lattice.

    This wrapper stores the section's offset, matrix and quadratic tensor
    on ``lattice.B``, ``lattice.R``, ``lattice.T`` and ``lattice.T_sym``.
    Steering into a nonlinear element can change the linear coefficient
    when using ``SecondTM``. For first-order design optics with energy at
    the lattice entrance, use ``MagneticLattice.first_order_transfer_matrix``.

    Examples
    --------
    >>> import ocelot as ocl
    >>> d = ocl.Drift(l=2.)
    >>> lat = ocl.MagneticLattice([d])
    >>> r = ocl.lattice_transfer_map(lat, energy=1., start=d.centre, stop=d.exit)
    >>> float(r[0, 1])
    1.0
    """
    offset, matrix, tensor = lattice.transfer_maps(energy, start=start, stop=stop)
    lattice.T_sym = tensor
    lattice.T = tensor
    lattice.R = matrix
    lattice.B = offset
    return matrix


_TraceObject = TypeVar("_TraceObject", Particle, Twiss)
_Observations: TypeAlias = Iterable[Observation | OpticElement] | Observation | OpticElement
_Attachment: TypeAlias = bool | Iterable[OpticElement] | None


def _resolve_observations(
    lattice: MagneticLattice,
    observations: _Observations | None,
    n_points: int | None,
    attach2elem: _Attachment,
) -> list[ResolvedObservation] | None:
    """Convert each request to a sequence index and face before propagation.

    Preserve order and duplicates. An empty list requests no samples, whereas
    ``None`` retains the ordinary map or distance grid. Reject incompatible
    sampling modes before any element can be modified.
    """
    if observations is None:
        return None
    if n_points is not None:
        raise ValueError("observations and nPoints cannot be combined")
    attachment_disabled = attach2elem is None or (
        isinstance(attach2elem, (bool, np.bool_)) and not attach2elem
    )
    if not attachment_disabled:
        raise ValueError("observations and attach2elem cannot be combined")
    if isinstance(observations, (Observation, OpticElement)):
        observations = [observations]
    return [lattice.resolve_observation(value) for value in observations]


def _continue_design_phase(point: Twiss, previous: Twiss, element: OpticElement, energy: float) -> None:
    """Recover complete oscillations resolved by earlier samples inside this element."""
    missed = np.array([previous.mux - point.mux, previous.muy - point.muy])
    if max(missed) <= 1e-12:
        return
    # In an uncoupled element Courant–Snyder phase increases with s. The
    # phase of an arbitrary coupled position projection may move backwards.
    for tm in element.first_order_tms:
        R = tm.get_params(energy).get_rotated_R()
        if R[:2, 2:4].any() or R[2:4, :2].any():
            return
        energy += tm.get_delta_e()
    turns = np.maximum(0., np.ceil((missed - 1e-12) / (2 * np.pi)))
    point.mux += turns[0] * 2 * np.pi
    point.muy += turns[1] * 2 * np.pi


def _phase_probes(element: OpticElement, length: float) -> Iterable[float]:
    """Return interior distances [m] from the entrance of a hard-edge magnet.

    A focusing plane in a quadrupole or bend can complete a full oscillation
    over ``length`` [m]. In that case, keep probe intervals shorter than half
    the shortest oscillation wavelength so phase wrapping is detectable.
    Short sections need no extra map evaluations.
    """
    if not length:
        return ()
    k1 = getattr(element.element, "k1", 0.)
    curvature = element.angle / element.l
    max_focusing = max(k1 + curvature**2, -k1)
    phase_squared = max_focusing * length**2
    if phase_squared < (2 * np.pi)**2:
        return ()
    divisions = int(np.sqrt(phase_squared) / np.pi) + 1
    return np.linspace(0., length, divisions + 1)[1:-1]


def _resolve_design_phase(point: Twiss, entrance: Twiss, element: OpticElement, length: float) -> None:
    """Restore full phase turns in ``point.mux`` and ``point.muy`` [rad] in place.

    ``point`` already contains the design optics at ``length`` [m] from the
    element entrance. Each interior probe starts from the same ``entrance``.
    Only the phase is continued, and only across uncoupled transport.
    """
    previous = entrance
    for z in _phase_probes(element, length):
        partial = entrance
        for tm in element.get_section_tms(z, first_order_only=True):
            partial = tm * partial
        _continue_design_phase(partial, previous, element, entrance.E)
        previous = partial
    if previous is not entrance:
        _continue_design_phase(point, previous, element, entrance.E)


def _design_at_face(element: OpticElement, entrance: _TraceObject, face: Face) -> _TraceObject:
    """Return an independent design Twiss or Particle at a resolved face.

    The supplied state precedes the entrance edge. The centre includes the
    entrance edge and half the body. The exit includes all maps. The lattice
    resolver has already mapped a thin element's centre to its exit.
    """
    if face == "entrance":
        point = deepcopy(entrance)
    else:
        if face == "centre":
            length = element.l / 2
            maps = element.get_section_tms(length, first_order_only=True)
        else:
            length = element.l
            maps = element.first_order_tms
        # A Particle is advanced in place, whereas each Twiss map returns a new object.
        point = deepcopy(entrance) if isinstance(entrance, Particle) else entrance
        for tm in maps:
            point = tm * point
        if isinstance(point, Twiss):
            _resolve_design_phase(point, entrance, element, length)
    point.id = element.id
    return point


def _trace_observations(
    lattice: MagneticLattice,
    obj: _TraceObject,
    positions: list[ResolvedObservation],
    advance: Callable[[OpticElement, _TraceObject, Face], _TraceObject] = _design_at_face,
) -> list[_TraceObject]:
    """Return independent samples in request order from one forward traversal.

    Keying by sequence index and face distinguishes thin elements at the
    same longitudinal position. ``advance`` evaluates a centre or exit from
    the entrance state. Only the exit advances the state of the main trace.
    """
    requested = set(positions)
    last_index = max((index for index, _ in requested), default=-1)
    samples: dict[ResolvedObservation, _TraceObject] = {}
    for index in range(last_index + 1):
        element = lattice.sequence[index]
        if (index, "entrance") in requested:
            samples[index, "entrance"] = _design_at_face(element, obj, "entrance")
        if (index, "centre") in requested:
            samples[index, "centre"] = advance(element, obj, "centre")
        if index < last_index or (index, "exit") in requested:
            # Always advance from the element entrance, including when a centre
            # was sampled. An RF body split into two halves can change the map.
            obj = advance(element, obj, "exit")
            if (index, "exit") in requested:
                samples[index, "exit"] = obj
    return [deepcopy(samples[key]) for key in positions]


def trace_z(
    lattice: MagneticLattice,
    obj0: _TraceObject,
    z_array: Iterable[float] | _Observations,
) -> list[_TraceObject]:
    """Sample design transport at distances from the entrance [m] or element faces.

    Numerical positions are relative to the lattice entrance. At zero the
    result is the supplied entrance state. At a downstream boundary it is
    the state after the exit face and all thin elements there.

    To distinguish thin elements, supply faces instead of distances. A
    plain element selects its exit. Mixing distances and faces raises
    ``TypeError``. The output contains one copy per request, in input order,
    with the same type and longitudinal origin as ``obj0``.

    Examples
    --------
    >>> import ocelot as ocl
    >>> from ocelot.cpbd.optics import trace_z
    >>> kick = ocl.Hcor(angle=0.001)
    >>> lat = ocl.MagneticLattice([kick])
    >>> before, after = trace_z(lat, ocl.Particle(E=1.), [kick.entrance, kick.exit])
    >>> float(after.px - before.px)
    0.001
    """
    positions = [z_array] if isinstance(z_array, (Observation, OpticElement)) else list(z_array)
    faces = [z for z in positions if isinstance(z, (Observation, OpticElement))]
    if faces:
        if len(faces) != len(positions):
            raise TypeError("trace_z expects either distances or element observations")
        return trace_obj(lattice, obj0, observations=faces)
    samples = [None] * len(positions)
    entrance = deepcopy(obj0)
    previous_partial = None
    start = 0.
    i = 0
    for index in np.argsort(positions, kind="stable"):
        z = positions[index]
        if z <= 0.:
            samples[index] = deepcopy(obj0)
            continue
        while i < len(lattice.sequence):
            elem = lattice.sequence[i]
            end = start + elem.l
            if z < end - 1e-12:
                break
            energy = entrance.E
            for tm in elem.first_order_tms:
                entrance = tm * entrance
            if previous_partial is not None:
                _continue_design_phase(entrance, previous_partial, elem, energy)
                previous_partial = None
            i += 1
            start = end
        sample = deepcopy(entrance)
        if i < len(lattice.sequence) and z > start:
            elem = lattice.sequence[i]
            for tm in elem.get_section_tms(z - start, first_order_only=True):
                sample = tm * sample
            if isinstance(sample, Twiss):
                if previous_partial is not None:
                    _continue_design_phase(sample, previous_partial, elem, entrance.E)
                previous_partial = sample
        samples[index] = sample
    return samples


def _resolve_attachment_targets(
    lattice: MagneticLattice,
    attach2elem: _Attachment,
) -> list[tuple[OpticElement, int]]:
    """Resolve the elements that will receive an exit sample in ``elem.tws``.

    Each target must be a unique object in the lattice. Validate all targets
    before assignment to avoid partial changes if any position is ambiguous.
    An observation is a position and cannot hold a result.
    """
    if attach2elem is None:
        return []
    if isinstance(attach2elem, (bool, np.bool_)):
        if not attach2elem:
            return []
        requested = lattice.sequence
    else:
        try:
            requested = list(attach2elem)
        except TypeError as exc:
            raise TypeError("attach2elem must be a bool or an iterable of element instances") from exc

    targets = []
    seen = set()
    for element in requested:
        if isinstance(element, Observation):
            raise ValueError("attach2elem expects element instances. Use observations= to sample faces.")
        identity = id(element)
        if identity in seen:
            continue
        index = lattice.resolve_element_index(element)
        targets.append((element, index))
        seen.add(identity)
    return targets


def trace_obj(
    lattice: MagneticLattice,
    obj: _TraceObject,
    nPoints: int | None = None,
    attach2elem: _Attachment = False,
    *,
    observations: _Observations | None = None,
) -> list[_TraceObject]:
    """Propagate a Twiss or Particle through the first-order design maps.

    By default the returned list includes ``obj`` at the entrance and the
    result of each map. In this mode ``attach2elem`` can store exit states
    on selected unique elements. Use ``nPoints`` for a uniform grid or
    ``observations`` for independent samples at specific element faces.
    Explicit observations preserve the input order and use the entrance
    energy [GeV] and position [m] of ``obj``.

    Examples
    --------
    >>> import ocelot as ocl
    >>> from ocelot.cpbd.optics import trace_obj
    >>> d = ocl.Drift(l=2.)
    >>> lat = ocl.MagneticLattice([d, d])
    >>> point, = trace_obj(lat, ocl.Particle(E=1.), observations=d.centre(occurrence=1))
    >>> float(point.s)
    3.0
    """
    positions = _resolve_observations(lattice, observations, nPoints, attach2elem)
    if positions is not None:
        return _trace_observations(lattice, obj, positions)

    attachment_targets = _resolve_attachment_targets(lattice, attach2elem)
    if attachment_targets and nPoints is not None:
        raise ValueError("attach2elem requires nPoints=None so element exits are available")

    if nPoints is None:
        obj_list = [obj]
        element_exit_objects = []
        for e in lattice.sequence:
            for tm in e.first_order_tms:
                if isinstance(obj, Particle):
                    # Particle tracking is in-place. Each observation needs its own state.
                    obj = deepcopy(obj)
                    tm.apply(obj)
                else:
                    obj = tm * obj
                obj.id = e.id
                obj_list.append(obj)
            element_exit_objects.append(obj)

        # Attach only after successful propagation so a failed calculation
        # cannot leave a partially updated lattice.
        for element, index in attachment_targets:
            element.tws = element_exit_objects[index]
    else:
        z_array = np.linspace(0, lattice.totalLen, nPoints, endpoint=True)
        obj_list = trace_z(lattice, obj, z_array)
    return obj_list


def _periodic_twiss_from_matrix(tws: Twiss, R: np.ndarray, dispersion_map: np.ndarray) -> Twiss:
    """Match two uncoupled design ellipses and solve the affine dispersion fixed point."""
    tws = Twiss(tws)
    roundoff = 64 * np.finfo(float).eps * max(1., np.linalg.norm(R))
    if np.any(abs(R[:2, 2:4]) > roundoff) or np.any(abs(R[2:4, :2]) > roundoff):
        raise _CoupledDesignOpticsError(
            "Periodic design optics requires an uncoupled transverse one-turn map; "
            "use periodic_twiss(..., reference_orbit='closed') for coupled rings"
        )

    # Match the ellipse shape after removing the actual area damping of
    # each plane. At low energy the travelling-wave map damps by pi/pf.
    R = R.copy()
    for plane in (slice(0, 2), slice(2, 4)):
        block = R[plane, plane]
        area = np.linalg.det(block)
        if not np.isfinite(area) or area <= 0.:
            raise UnstableLatticeError(np.trace(R[:2, :2]) / 2., np.trace(R[2:, 2:]) / 2.,
                                       detail="nonpositive or nonfinite transverse map determinant")
        if abs(area - 1.) > 1e-14:
            block /= np.sqrt(area)

    cosmx = (R[0, 0] + R[1, 1]) / 2.
    cosmy = (R[2, 2] + R[3, 3]) / 2.

    if (
        not np.isfinite(cosmx)
        or not np.isfinite(cosmy)
        or abs(cosmx) >= 1
        or abs(cosmy) >= 1
    ):
        raise UnstableLatticeError(cosmx, cosmy)
    sinmx = np.sign(R[0, 1]) * np.sqrt(1. - cosmx * cosmx)
    sinmy = np.sign(R[2, 3]) * np.sqrt(1. - cosmy * cosmy)

    tws.beta_x = abs(R[0, 1] / sinmx)
    tws.beta_y = abs(R[2, 3] / sinmy)

    tws.alpha_x = (R[0, 0] - R[1, 1]) / (2. * sinmx)
    tws.alpha_y = (R[2, 2] - R[3, 3]) / (2. * sinmy)
    tws.xy = tws.xpy = tws.ypx = tws.pxpy = 0.
    tws._unit_moments = None
    tws._update_plane_moments()
    tws.Dx, tws.Dxp, tws.Dy, tws.Dyp = np.linalg.solve(np.eye(4) - dispersion_map[:, :4], dispersion_map[:, 4])
    return tws


def _prepare_entrance_twiss(tws0: Twiss, reference_orbit: Particle | None = None) -> Twiss:
    """Form the entrance optics sample while preserving the caller's beam moments."""
    if not isinstance(tws0, Twiss):
        raise TypeError(f"tws0 must be a Twiss instance, got {type(tws0).__name__}")
    if not (0. < tws0.beta_x < np.inf and 0. < tws0.beta_y < np.inf):
        raise ValueError(
            "tws0.beta_x and tws0.beta_y must be positive; "
            "use periodic_twiss(lattice, ...) to calculate periodic optics"
        )
    if reference_orbit is None:
        entrance_twiss = deepcopy(tws0)
    else:
        from ocelot.cpbd.orbit_optics import twiss_at_launch

        entrance_twiss = twiss_at_launch(tws0, reference_orbit)
    entrance_twiss._update_plane_moments()
    return entrance_twiss


def twiss(
    lattice: MagneticLattice,
    tws0: Twiss,
    nPoints: int | None = None,
    return_df: bool = False,
    attach2elem: bool | Iterable[OpticElement] | None = False,
    *,
    reference_orbit: Particle | None = None,
    observations: _Observations | None = None,
) -> list[Twiss] | pd.DataFrame:
    """Propagate entrance Twiss parameters through a beamline.

    By default, each element supplies its first-order design map. To calculate
    focusing along a steered beam, pass its entrance particle. Ocelot tracks
    that particle and transports the beam ellipse with the derivative of the
    selected tracking map at each point on its trajectory. For example, an
    off-axis sextupole contributes linear focusing when its tracking map
    includes the sextupole field. To measure RK trajectories against surveyed
    element faces, use RungeKuttaOcelotTM with reference="nominal". A global
    RK bend returns positions on a fixed Cartesian Z plane.

    In an uncoupled line, ``mux`` and ``muy`` are the Courant–Snyder phase
    advances [rad]. A single map determines phase modulo 2π. To resolve
    multiple oscillations inside a long focusing element, request enough
    samples that consecutive phases advance by less than 2π. With explicit
    observations, whole turns in uncoupled quadrupoles and bends are resolved
    internally. Arbitrary lumped maps only supply a phase modulo 2π.
    To obtain normal-mode phases in a coupled ring, use
    :func:`periodic_twiss` with ``reference_orbit="closed"``.

    Across acceleration the design calculation retains Ocelot’s historical
    dispersion convention. For each energy-changing map with transverse
    block A, it transports incoming dispersion by A / det(A)**(1/4) and
    adds the map's dispersion column. With a reference particle, dispersion
    instead gives d(x, px, y, py)/d(delta_local) for fixed entrance arrival
    time, including time-of-flight and RF feedback along the beamline.
    Here delta_local = (E_particle - E_ref)/(p_ref c).

    :param lattice: beamline in tracking order.
    :param tws0: entrance optics with positive ``beta_x`` and ``beta_y`` [m].
                 Supply both geometric emittances [m rad] for physical beam
                 sizes. In coupled transport their ratio affects projected beta.
    :param nPoints: number of equally spaced samples along the whole beamline.
                    The default includes the entrance and the end of each map.
    :param return_df: return a pandas DataFrame with one row per sample.
    :param attach2elem: with ``nPoints=None``, pass ``True`` or an iterable of
                        elements to store exit optics as ``elem.tws``. Each
                        selected object must occur exactly once in the lattice.
    :param reference_orbit: ``None`` for design optics. Pass ``Particle()`` for
                            a zero launch at ``tws0.E`` [GeV], or, for example,
                            ``Particle(x=1e-3)`` for a 1 mm horizontal launch.
    :param observations: an element face or iterable of faces, for example
                         ``[q1.entrance, d.centre(occurrence=1), q2.exit]``.
                         A plain element selects its exit. Returns independent
                         samples in request order, including duplicates. Use
                         with ``nPoints=None`` and ``attach2elem=False``.
    :return: list of Twiss samples, or a DataFrame. At every sample,
             ``xx = beta_x * emit_x`` and ``yy = beta_y * emit_y`` are the
             betatron beam variances [m²]. With a particle launch,
             ``x, xp, y, yp, tau, p`` give the tracked orbit.

    Examples
    --------
    Sample a quadrupole and the second occurrence of a shared drift.

    >>> import ocelot as ocl
    >>> d = ocl.Drift(l=1.)
    >>> q = ocl.Quadrupole(l=.5, k1=1.)
    >>> line = ocl.MagneticLattice([d, q, d])
    >>> seed = ocl.Twiss(E=1., beta_x=2., beta_y=4.)
    >>> where = [q.entrance, q.centre, q.exit, d.centre(occurrence=1)]
    >>> [float(t.s) for t in ocl.twiss(line, seed, observations=where)]
    [1.0, 1.25, 1.5, 2.0]
    """
    positions = _resolve_observations(lattice, observations, nPoints, attach2elem)
    attachment_targets = _resolve_attachment_targets(lattice, attach2elem)
    if attachment_targets and nPoints is not None:
        raise ValueError("attach2elem requires nPoints=None so element exits are available")

    entrance_twiss = _prepare_entrance_twiss(tws0, reference_orbit)

    if reference_orbit is None and positions is not None:
        twiss_list = _trace_observations(lattice, entrance_twiss, positions)
    elif reference_orbit is None:
        attachment_elements = [element for element, _index in attachment_targets]
        twiss_list = trace_obj(lattice, entrance_twiss, nPoints, attachment_elements)
    else:
        from ocelot.cpbd.orbit_optics import trace_orbit_optics

        twiss_list = trace_orbit_optics(lattice, entrance_twiss, nPoints, attachment_targets,
                                        observations=positions)

    if return_df:
        twiss_list = twiss_iterable_to_df(twiss_list)

    return twiss_list


def periodic_twiss(
    lattice: MagneticLattice,
    tws0: Twiss | None = None,
    nPoints: int | None = None,
    return_df: bool = False,
    attach2elem: bool | Iterable[OpticElement] | None = False,
    *,
    reference_orbit: Particle | Literal["closed"] | None = None,
    observations: _Observations | None = None,
) -> list[Twiss] | pd.DataFrame:
    """Match the entrance optics to one turn and propagate it around the ring.

    The default uses the design maps and requires an uncoupled transverse
    one-turn matrix. In an accelerating cell it matches the ellipse shapes
    for a single pass at the supplied entrance energy. For a coupled ring or
    a distorted orbit, pass ``reference_orbit="closed"``. The active tracking maps then determine the
    transverse closed orbit and the two normal modes of small oscillations
    about it. This calculation assumes fixed momentum and time-independent
    transverse motion. The arrival time may slip from turn to turn.

    The mode with larger horizontal symplectic action fraction receives the
    first emittance. At equal participation the smaller fractional tune comes
    first. Near coincident tunes the mode directions can be sensitive to small
    changes in the map, even when the two tunes and emittances are accurate.

    :param lattice: one turn of the ring or one repeating cell.
    :param tws0: optional beam parameters giving the energy [GeV] and
                 geometric emittances [m rad]. In closed-orbit optics,
                 ``emit_x`` and ``emit_y`` weight the horizontal-like and vertical-like modes. The
                 returned beta, alpha and emittances describe the beam
                 projected onto the local horizontal and vertical planes.
    :param reference_orbit: ``None`` for design optics. Use ``"closed"`` to
                            start the orbit search at zero or pass a
                            ``Particle`` to set the transverse starting guess,
                            entrance ``tau`` [m] and ``p = (E-E0)/(p0*c)``.
    :param observations: sample explicit element faces as in :func:`twiss`.
                         The periodic solution still uses the entire ring.
    :param nPoints: number of samples on a uniform grid. Omit for explicit faces.
    :param return_df: return one DataFrame row per requested sample.
    :param attach2elem: store exit states on unique elements using the default grid.
    :return: Twiss samples along the ring. Sampling, DataFrame output and
             element attachment follow :func:`twiss`. In closed-orbit optics,
             ``mux`` and ``muy`` [rad] follow the phases of the horizontal and
             vertical position projections of the respective normal modes.

    Raises
    ------
    UnstableLatticeError
        If the transverse motion has no stable periodic solution.
    ValueError
        If the design one-turn matrix couples the planes, or the requested
        closed orbit or its symplectic transverse normal modes cannot be found.

    Examples
    --------
    Evaluate matched optics at the two quadrupole centres of a FODO cell.

    >>> import ocelot as ocl
    >>> qf = ocl.Quadrupole(l=.25, k1=1.8)
    >>> qd = ocl.Quadrupole(l=.25, k1=-1.7)
    >>> d = ocl.Drift(l=.7)
    >>> ring = ocl.MagneticLattice([qf, d, qd, d])
    >>> focus, defocus = ocl.periodic_twiss(ring, observations=[qf.centre, qd.centre])
    >>> float(focus.s), float(defocus.s)
    (0.125, 1.075)
    """

    if reference_orbit is not None:
        from ocelot.cpbd.orbit_optics import closed_orbit_optics, trace_orbit_optics

        positions = _resolve_observations(lattice, observations, nPoints, attach2elem)
        targets = _resolve_attachment_targets(lattice, attach2elem)
        if targets and nPoints is not None:
            raise ValueError("attach2elem requires nPoints=None so element exits are available")
        matched_twiss, modes = closed_orbit_optics(lattice, tws0, reference_orbit)
        samples = trace_orbit_optics(lattice, matched_twiss, nPoints, targets, modes,
                                     observations=positions)
        return twiss_iterable_to_df(samples) if return_df else samples

    matched_twiss = lattice.periodic_twiss(tws=tws0)
    return twiss(
        lattice,
        matched_twiss,
        nPoints=nPoints,
        return_df=return_df,
        attach2elem=attach2elem,
        observations=observations,
    )


def twiss_fast(lattice, tws0):
    """
    twiss parameters calculation

    :param lattice: lattice, MagneticLattice() object
    :param tws0: explicit initial Twiss parameters.
    :param nPoints: number of points per cell. If None, then twiss parameters are calculated at the end of each element.
    :return: list of Twiss() objects
    """
    tws0 = _prepare_entrance_twiss(tws0)

    obj_list = [tws0]
    for e in lattice.fast_seq:
        e.transfer_map.R = lambda x: e.transfer_map._r
        tws0 = e.transfer_map * tws0
        tws0.id = e.id
        obj_list.append(tws0)
    return obj_list



class MethodTM:
    """
    The class creates a transfer map for elements that depend on user-defined parameters ("parameters").
    By default, the parameters = {"global": TransferMap}, which means that all elements will have linear transfer maps.
    You can also specify different transfer maps for any type of element.

    Example:
    --------
    # use linear matrices for all elements except Sextupole which will have nonlinear kick map (KickTM)
    method = MethodTM()
    method.global_method = TransferMap
    method.params[Sextupole] = KickTM

    # All elements are assigned matrices of the second order.
    # For elements for which there are no matrices of the second order are assigned default matrices, e.g. linear matrices.
    method2 = MethodTM()
    method2.global_method = SecondTM

    """

    def __init__(self, params=None):
        logger.warning("obsolete, use dictionary instead: {'global': SecondTM}")
        if params is None:
            self.params = {'global': TransferMap}
        else:
            self.params = params

        if "global" in self.params:
            self.global_method = self.params['global']
        else:
            self.global_method = TransferMap
        self.sec_order_mult = SecondOrderMult()
        self.nkick = self.params['nkick'] if 'nkick' in self.params else 1

    def to_dict(self):
        res = self.params
        if self.params.get('global') != self.global_method:
            res['global'] = self.global_method
        if self.params.get('nkick', 1) != self.nkick:
            res['nkick'] = self.nkick

        # OLD BEHAVIOR: old CorrectorTM has been splitted in First Order and Second Order to keep
        # the old behavior VCor's and Hcor's tm is set to SecondTM which is equal to
        # the old CorrectorTM.
        if not res.get('Vcor'):
            res['Vcor'] = SecondTM

        if not res.get('Hcor'):
            res['Hcor'] = SecondTM
        return res

'''
returns two solutions for a periodic fodo, given the mean beta
initial betas are at the center of the focusing quad
'''


def fodo_parameters(betaXmean=36.0, L=10.0, verbose=False):
    lquad = 0.001

    kap1 = np.sqrt(1.0 / 2.0 * (
        (betaXmean / L) * (betaXmean / L) + (betaXmean / L) * np.sqrt(-4.0 + (betaXmean / L) * (betaXmean / L))))
    kap2 = np.sqrt(1.0 / 2.0 * (
        (betaXmean / L) * (betaXmean / L) - (betaXmean / L) * np.sqrt(-4.0 + (betaXmean / L) * (betaXmean / L))))

    k = 1.0 / (lquad * L * kap2)

    f = 1.0 / (k * lquad)

    kappa = f / L
    betaMax = np.array(
        (L * kap1 * (kap1 + 1) / np.sqrt(kap1 * kap1 - 1), L * kap2 * (kap2 + 1) / np.sqrt(kap2 * kap2 - 1)))
    betaMin = np.array(
        (L * kap1 * (kap1 - 1) / np.sqrt(kap1 * kap1 - 1), L * kap2 * (kap2 - 1) / np.sqrt(kap2 * kap2 - 1)))
    betaMean = np.array(
        (L * kap2 * kap2 / (np.sqrt(kap2 * kap2 - 1.0)), L * kap1 * kap1 / (np.sqrt(kap1 * kap1 - 1.0))))
    k = np.array((1.0 / (lquad * L * kap1), 1.0 / (lquad * L * kap2)))

    if verbose:
        print('********* calculating fodo parameters *********')
        print('fodo parameters:')
        print('k*l=', k * lquad)
        print('f=', L * kap1, L * kap2)
        print('kap1=', kap1)
        print('kap2=', kap2)
        print('betaMax=', betaMax)
        print('betaMin=', betaMin)
        print('betaMean=', betaMean)
        print('*********                             *********')

    return k * lquad, betaMin, betaMax, betaMean
