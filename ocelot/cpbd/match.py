from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from copy import copy, deepcopy
from typing import Literal, TypeAlias, TypeVar

import numpy as np
from scipy.optimize import OptimizeResult, differential_evolution, fmin, fmin_bfgs, fmin_cg, minimize

from ocelot.cpbd.beam_params import radiation_integrals
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.beam import Particle, ParticleArray, Twiss, get_envelope
from ocelot.cpbd.elements.bend import Bend
from ocelot.cpbd.elements.cavity import Cavity
from ocelot.cpbd.elements.drift import Drift
from ocelot.cpbd.elements.monitor import Monitor
from ocelot.cpbd.elements.quadrupole import Quadrupole
from ocelot.cpbd.elements.rbend import RBend
from ocelot.cpbd.elements.sbend import SBend
from ocelot.cpbd.elements.solenoid import Solenoid
from ocelot.cpbd.track import track
from ocelot.cpbd.navi import Navigator
from ocelot.cpbd.observation import Face, Observation, ResolvedObservation
from ocelot.cpbd.optics import (
    UnstableLatticeError, _design_at_face, _resolve_design_phase, lattice_transfer_map, twiss,
)
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.physics_proc import PhysProc
from ocelot.cpbd.tm_utils import SecondOrderMult


_Location: TypeAlias = OpticElement | Observation
_FaceKeys: TypeAlias = dict[ResolvedObservation, list[Observation]]
_Rules: TypeAlias = dict[str | _Location, dict]
_References: TypeAlias = dict[_Location, Twiss | None]
_ConstraintKey = TypeVar("_ConstraintKey", bound=str | _Location)
_Constraints: TypeAlias = Mapping[_ConstraintKey, bool | float | dict]
_Variable: TypeAlias = OpticElement | tuple[Quadrupole, ...] | list[Twiss | str] | dict[Quadrupole, float]
_Bounds: TypeAlias = Sequence[float] | None


def _constraint_faces(
    lat: MagneticLattice,
    constr: _Constraints[_ConstraintKey],
    references: Iterable[_Location],
) -> _FaceKeys:
    """Resolve each explicit constraint, reference and delta endpoint.

    The result groups the original keys by sequence index and normalized
    face. Distinct selectors may name one position, while successive thin
    elements at the same distance must remain distinguishable. Plain keys
    are evaluated separately at their historical sampling points.
    """
    locations: _FaceKeys = {}
    delta = constr.get("delta")
    delta_keys = delta.keys() if isinstance(delta, dict) else ()
    for key in dict.fromkeys((*constr, *references, *delta_keys)):
        if isinstance(key, Observation):
            locations.setdefault(lat.resolve_observation(key), []).append(key)
    return locations


def _reference_points(lat: MagneticLattice, rules: _Rules) -> _References:
    """Validate upstream references and return empty sample slots for one trial.

    In ``["->", q.centre, 2.0]``, the reference must identify one placement
    even if ``q`` has no target of its own. Check each distinct reference
    once before fitting. The optimizer copies the empty slots each trial
    so a previous trial's Twiss values cannot satisfy a downstream rule.
    """
    references: _References = {
        rule[1]: None
        for conditions in rules.values()
        for rule in conditions.values()
        if isinstance(rule, list) and rule and rule[0] == "->"
    }
    for reference in references:
        lat.resolve_element_index(reference)
    return references


def _point_penalty(
    key: _Location,
    point: Twiss,
    rules: _Rules,
    references: _References,
    weights: Callable[[str], float],
) -> float:
    """Evaluate the dictionary matchers' constraints at one optical state.

    Global inequalities apply only to the original sampling grid. Adding
    a centre target must not count the same global constraint a second time.
    Store upstream samples before evaluating local rules. A reference rule
    compares against a sampled number plus an optional offset.
    """
    penalty = 0.0
    if not isinstance(key, Observation):
        for quantity, rule in rules.get("global", {}).items():
            if isinstance(rule, list):
                op, limit = rule[:2]
                value = getattr(point, quantity)
                if (op == "<" and value > limit) or (op == ">" and value < limit):
                    penalty += weights(quantity) * (value - limit) ** 2

    if key in references:
        references[key] = deepcopy(point)

    for quantity, rule in rules.get(key, {}).items():
        value = getattr(point, quantity)
        if isinstance(rule, str):
            continue  # Symbolic targets have no numerical penalty.
        if not isinstance(rule, list):
            penalty += weights(quantity) * (rule - value) ** 2
            continue

        op, target = rule[:2]
        if op == "->":
            reference = references[target]
            if reference is None:
                message = f"Reference {target.id} must precede {key.id} in the lattice."
                if isinstance(target, Observation) or isinstance(key, Observation):
                    raise ValueError(message)
                # Legacy plain-element constraints report and skip missing samples.
                print(f"Constraint error: {message}")
                continue
            offset = float(rule[2]) if len(rule) > 2 else 0.0
            penalty += (value - (getattr(reference, quantity) + offset)) ** 2
            continue

        compared = abs(value) if op in ("a<", "a>") else value
        if ((op in ("<", "a<") and compared > target) or
                (op in (">", "a>") and compared < target)):
            penalty += weights(quantity) * (compared - target) ** 2
        # Preserve the legacy unweighted term for negative values in inequalities.
        if value < 0:
            penalty += (value - target) ** 2
    return penalty


def _element_points(
    index: int,
    element: OpticElement,
    entrance: Twiss,
    locations: _FaceKeys,
) -> Iterator[tuple[_Location, Twiss]]:
    """Yield the constraint key and design Twiss for one lattice occurrence.

    Sample an explicit centre from the entrance before traversing the
    complete element. This preserves the original map and edge sequence.
    Plain keys see every map output, whereas an explicit exit sees only
    the final output, with complete phase turns restored in radians.
    """
    face: Face
    for face in ("entrance", "centre"):
        for key in locations.get((index, face), ()):
            yield key, _design_at_face(element, entrance, face)
    point = entrance
    for tm in element.first_order_tms:
        point = tm * point
        yield element, point
    if locations:
        _resolve_design_phase(point, entrance, element, element.l)
    for key in locations.get((index, "exit"), ()):
        yield key, point


class _EnvelopeProbe(PhysProc):
    """Measure a tracked beam at a face without saving a bunch per target."""

    def __init__(self, bounds: _Bounds, slice: str | None) -> None:
        """Use the same longitudinal bounds and slice centre as tracking."""
        super().__init__()
        self.bounds = bounds
        self.slice = slice
        self.point: Twiss | None = None

    def apply(self, p_array: ParticleArray, dz: float) -> None:
        """Save the instantaneous envelope at the navigator position in metres.

        This point process leaves the particles untouched. No integration
        over the tracking step ``dz`` is needed to measure the envelope.
        """
        self.point = get_envelope(p_array, bounds=self.bounds, slice=self.slice)
        self.point.s = self.z0


def _beam_points(
    lat: MagneticLattice,
    navi: Navigator,
    p_array: ParticleArray,
    locations: _FaceKeys,
    bounds: _Bounds,
    slice: str | None,
) -> Iterator[tuple[_Location, Twiss]]:
    """Track a trial bunch once and yield each constraint key and its envelope.

    Plain elements use the history entry nearest their entrance in metres.
    A temporary navigator records explicit faces with one point process
    per resolved position, including distinct kicks at the same distance.
    ``bounds`` and ``slice`` apply to both kinds of samples. A missing
    sample raises ``ValueError``, for example after total particle loss.
    """
    if locations:
        # Resetting this shallow copy gives it its own process table and
        # preserves the live lattice used by the optimizer.
        navi = copy(navi)
    navi.go_to_start()
    probes = {position: _EnvelopeProbe(bounds, slice) for position in locations}
    if probes:
        points = [Observation(*position) for position in probes]
        navi.add_physics_processes(probes.values(), points, points)
    history, _ = track(lat, p_array, navi, print_progress=False, bounds=bounds, slice=slice)
    positions = np.array([tw.s for tw in history])
    entrance_s = 0.
    for index, element in enumerate(lat.sequence):
        nearest = np.abs(positions - entrance_s).argmin()
        yield element, history[nearest]
        entrance_s += element.l
        face: Face
        for face in ("entrance", "centre", "exit"):
            for key in locations.get((index, face), ()):
                point = probes[index, face].point
                if point is None:
                    raise ValueError(f"Tracking did not reach observation {key.id}.")
                yield key, point


def _design_weights(val: str) -> float:
    """Return the default weight of a design optics constraint in ``match``."""
    if val == 'periodic':
        return 10000001.0
    if val == 'total_len':
        return 10000001.0
    if val in ['Dx', 'Dy']:
        return 10000002.0
    if val in ['Dxp', 'Dyp']:
        return 10000003.0
    if val == 'tau':
        return 10000004.0
    if val == 'i5':
        return 1.e14
    if val == 'negative_length':
        return 1.5e6
    if val in ['alpha_x', 'alpha_y']:
        return 100007.0
    if val in ['mux', 'muy']:
        return 10000006.0
    if val in ['beta_x', 'beta_y']:
        return 100007.0
    return 0.0001


def match(
    lat: MagneticLattice,
    constr: _Constraints[_ConstraintKey],
    vars: Sequence[_Variable],
    tw: Twiss,
    verbose: bool = True,
    max_iter: int = 1000,
    method: Literal["simplex", "cg", "bfgs"] = "simplex",
    weights: Callable[[str], float] = _design_weights,
    vary_bend_angle: bool = False,
    min_i5: bool = False,
    tol: float = 1e-5,
) -> np.ndarray:
    """Fit design optics to a dictionary of Twiss constraints.

    Parameters
    ----------
    lat, tw
        Lattice and entrance optics. Positions are measured in metres
        from the lattice entrance. Phase advances are in radians.
    constr
        A plain element key applies after each map at every placement.
        An observation selects one face of one placement. Each key maps
        quantity names to numerical targets or comparison rules, e.g.
        ``{"beta_x": ["<", 10.], "alpha_x": 0.}``. The operators ``a<``
        and ``a>`` compare magnitudes. Use ``["->", earlier_face, offset]``
        to target the value at an earlier position plus an offset. An
        explicit reference downstream of the target raises ``ValueError``.

        The special keys ``"periodic"``, ``"total_len"`` and ``"global"``
        select periodic entrance optics, a total length in metres and
        inequalities applied after every map. The experimental ``"delta"``
        constraint uses the second value minus the first, e.g.
        ``{q.entrance: ["mux", 0.], q.exit: ["mux", 0.], "val": 1., "weight": 100.}``.
        Supply exactly two location keys in the delta dictionary. Each
        endpoint and each ``->`` reference must identify one placement.
        A plain element supplies the value after its final map and raises
        ``ValueError`` if absent or repeated. Select a repeated element by
        its zero-based occurrence.
    vars
        Knobs in optimizer order. Vary an element, a seed field such as
        ``[tw, "beta_x"]``, a tuple of quadrupoles sharing one strength,
        or a dictionary mapping each quadrupole to its strength scale.
        Trials update lattice elements in place. Fitted seed fields are
        written to ``tw``.
    verbose, max_iter, method, tol
        Print trial errors, limit iterations, select the SciPy optimizer
        and set its stopping tolerance.
    weights
        Return the penalty weight for a quantity name.
    vary_bend_angle, min_i5
        Vary bend angle in radians instead of strength, or include the
        fifth radiation integral in the objective, respectively.

    Returns
    -------
    numpy.ndarray
        Fitted values in the order of ``vars``.

    Examples
    --------
    To match the horizontal beta to 5 m at the second placement of ``q``,
    vary the shared quadrupole strength::

        targets = {q.centre(occurrence=1): {"beta_x": 5.}}
        strengths = match(lat, targets, [q], tw, verbose=False)

    To place a downstream marker 3 m after the first exit of a shared
    drift ``d``, vary a separate drift between that exit and the marker::

        targets = {end: {"s": ["->", d.exit(occurrence=0), 3.]}}
        lengths = match(lat, targets, [gap], tw, verbose=False)
    """

    rules: _Rules = {
        key: value for key, value in constr.items() if isinstance(value, dict)
    }
    empty_references = _reference_points(lat, rules)
    delta = rules.get("delta")
    if delta is not None:
        endpoints = [key for key in delta if isinstance(key, (OpticElement, Observation))]
        for endpoint in endpoints:
            lat.resolve_element_index(endpoint)
        if len(endpoints) != 2:
            raise ValueError("A delta constraint requires exactly two element or observation keys.")
        start, stop = endpoints
    total_len = constr.get("total_len")

    def errf(x: np.ndarray) -> float:
        """Apply one trial vector and accumulate weighted design optics penalties."""
        tw_loc = deepcopy(tw)
        tw0 = deepcopy(tw)

        for i, variable in enumerate(vars):
            if isinstance(variable, Drift):
                if x[i] < 0:
                    return weights('negative_length')

                variable.l = x[i]
            if isinstance(variable, Quadrupole):
                variable.k1 = x[i]
            if isinstance(variable, Solenoid):
                variable.k = x[i]
            if isinstance(variable, (RBend, SBend, Bend)):
                if vary_bend_angle:
                    variable.angle = x[i]
                else:
                    variable.k1 = x[i]
            if isinstance(variable, list):
                if isinstance(variable[0], Twiss) and isinstance(variable[1], str):
                    k = variable[1]
                    setattr(tw_loc, k, x[i])
            if isinstance(variable, tuple):
                for quadrupole in variable:
                    quadrupole.k1 = x[i]
            if isinstance(variable, dict):
                for quadrupole, scale in variable.items():
                    quadrupole.k1 = scale * x[i]

        err = 0.0
        if constr.get("periodic"):
            try:
                tw_loc = lat.periodic_twiss(tw_loc)
            except UnstableLatticeError:
                return weights('periodic')
            tw0 = deepcopy(tw_loc)

        references = empty_references.copy()
        tw_loc.s = 0.
        locations = _constraint_faces(lat, constr, references)
        for index, element in enumerate(lat.sequence):
            for e, tw_loc in _element_points(index, element, tw_loc, locations):
                if delta is not None and e in delta:
                    quantity = delta[e][0]
                    delta[e][1] = getattr(tw_loc, quantity)
                err += _point_penalty(e, tw_loc, rules, references, weights)

        if isinstance(total_len, (int, float)):
            err = err + weights('total_len') * (tw_loc.s - total_len) ** 2

        if delta is not None:
            difference = delta[stop][1] - delta[start][1]
            err += delta["weight"] * (difference - delta["val"]) ** 2

        if min_i5:
            # evaluating integral parameters

            I1, I2, I3, I4, I5 = radiation_integrals(lat, tw0, nsuperperiod=1)
            err += I5 * weights('i5')

            Je = 2 + I4 / I2
            Jx = 1 - I4 / I2
            Jy = 1

            if Je < 0 or Jx < 0 or Jy < 0:
                err = 100000.0

        if verbose:
            print('iteration error:', err)
        return err

    x = [0.0] * len(vars)
    for i, variable in enumerate(vars):
        if isinstance(variable, list):
            if isinstance(variable[0], Twiss) and isinstance(variable[1], str):
                k = variable[1]
                x[i] = getattr(tw, k)
        if isinstance(variable, tuple):
            x[i] = variable[0].k1
        if isinstance(variable, dict):
            q = list(variable.keys())[0]
            x[i] = q.k1 / variable[q]
        if type(variable) is Quadrupole:
            x[i] = variable.k1
        if type(variable) is Drift:
            x[i] = variable.l
        if isinstance(variable, (RBend, SBend, Bend)):
            x[i] = variable.angle if vary_bend_angle else variable.k1

    print("initial value: x = ", x)
    if method == 'simplex':
        res = fmin(errf, x, xtol=tol, maxiter=max_iter, maxfun=max_iter)
    if method == 'cg':
        res = fmin_cg(errf, x, gtol=tol, epsilon=1.e-5, maxiter=max_iter)
    if method == 'bfgs':
        res = fmin_bfgs(errf, x, gtol=tol, epsilon=1.e-5, maxiter=max_iter)


    # Write optimized entrance fields back to the caller's seed.
    for i, variable in enumerate(vars):
        if isinstance(variable, list):
            if isinstance(variable[0], Twiss) and isinstance(variable[1], str):
                k = variable[1]
                setattr(tw, k, res[i])

    return res


def weights_default(val: str) -> float:
    """Return the default weight of an envelope constraint in ``match_beam``."""
    if val == 'periodic':
        return 1
    if val == 'total_len':
        return 1
    if val == 'Dx':
        return 1
    if val == 'Dxp':
        return 1
    if val == 'tau':
        return 1
    if val == 'i5':
        return 1
    if val == 'negative_length':
        return 1
    if val in ['alpha_x', 'alpha_y']:
        return 1000
    if val in ['mux', 'muy']:
        return 1
    if val in ['beta_x', 'beta_y']:
        return 1000
    return 1


def match_beam(
    lat: MagneticLattice,
    constr: _Constraints[_ConstraintKey],
    vars: Sequence[_Variable],
    p_array: ParticleArray,
    navi: Navigator,
    verbose: bool = True,
    max_iter: int = 1000,
    method: Literal["simplex", "cg", "bfgs", "powell", "diff_evolution"] = "simplex",
    weights: Callable[[str], float] = weights_default,
    vary_bend_angle: bool = False,
    min_i5: bool = False,
    bounds: _Bounds = None,
    slice: str | None = None,
) -> np.ndarray | OptimizeResult:
    """Fit tracked bunch envelopes to constraints at elements or explicit faces.

    Parameters
    ----------
    lat, vars
        Lattice and ordered knobs. Each trial updates the varied magnets
        or drift lengths in place.
    constr
        Map elements or observations to dictionaries of envelope targets
        such as ``{"beta_x": 5.}`` in metres. A plain element key samples the
        history nearest the entrance of every placement. Observations
        measure at the requested face, even between thin kicks at the
        same position.
        For ``["->", earlier_face, offset]`` the reference must identify one
        placement and be sampled first. A missing or ambiguous reference
        or a downstream explicit reference raises ``ValueError``.
    p_array, navi
        Initial bunch and navigator with the required physics processes.
        Each trial tracks a fresh bunch copy. When explicit faces are used,
        their temporary probes leave the supplied navigator unchanged.
    verbose, max_iter, method
        Print trial errors, limit iterations and select the SciPy optimizer.
    weights
        Return the penalty weight for a quantity name.
    vary_bend_angle, min_i5
        Vary bend angle in radians instead of strength, or include the
        fifth radiation integral in the objective, respectively.
    bounds, slice
        Optional lower and upper longitudinal bounds in units of rms
        bunch length. Use ``slice="Imax"`` to centre them at peak current.
        The default centre is the mean longitudinal coordinate.

    Returns
    -------
    numpy.ndarray or scipy.optimize.OptimizeResult
        Fitted knob values in input order. The Powell and differential
        evolution methods return a result object with those values in ``.x``.

    Examples
    --------
    Fit a waist immediately after the second thin lens::

        targets = {lens.exit(occurrence=1): {"alpha_x": 0.}}
        strengths = match_beam(lat, targets, [q], p_array, navi)

    Match the horizontal beta at a downstream marker to the value at
    the first lens exit plus 2 m. Occurrences are zero-based::

        targets = {end: {"beta_x": ["->", lens.exit(occurrence=0), 2.]}}
        strengths = match_beam(lat, targets, [q], p_array, navi)
    """
    run_number = 1

    rules: _Rules = {
        key: value for key, value in constr.items() if isinstance(value, dict)
    }
    empty_references = _reference_points(lat, rules)
    total_len = constr.get("total_len")

    def errf(x: np.ndarray) -> float:
        """Track a private bunch for this trial and sum the envelope penalties."""
        p_array0 = deepcopy(p_array)
        tws = get_envelope(p_array0, bounds=bounds, slice=slice)
        tw_loc = deepcopy(tws)
        tw0 = deepcopy(tws)
        nonlocal run_number

        for i, variable in enumerate(vars):
            if type(variable) is Drift:
                if x[i] < 0:
                    return weights('negative_length')
                variable.l = x[i]
            if type(variable) is Quadrupole:
                variable.k1 = x[i]
            if type(variable) is Solenoid:
                variable.k = x[i]
            if isinstance(variable, (RBend, SBend, Bend)):
                if vary_bend_angle:
                    variable.angle = x[i]
                else:
                    variable.k1 = x[i]
            if isinstance(variable, list):
                if isinstance(variable[0], Twiss) and isinstance(variable[1], str):
                    k = variable[1]
                    setattr(tw_loc, k, x[i])
            if isinstance(variable, tuple):
                for quadrupole in variable:
                    quadrupole.k1 = x[i]

        err = 0.0
        if constr.get("periodic") is True:
            try:
                tw_loc = lat.periodic_twiss(tw_loc)
            except UnstableLatticeError:
                return weights('periodic')
            tw0 = deepcopy(tw_loc)

        references = empty_references.copy()
        locations = _constraint_faces(lat, constr, references)
        for e, tw_loc in _beam_points(lat, navi, p_array0, locations, bounds, slice):
            err += _point_penalty(e, tw_loc, rules, references, weights)

        for variable in vars:
            if isinstance(variable, OpticElement):
                print(variable.id, variable.k1)
        if isinstance(total_len, (int, float)):
            err = err + weights('total_len') * (tw_loc.s - total_len) ** 2

        if min_i5:
            # evaluating integral parameters

            I1, I2, I3, I4, I5 = radiation_integrals(lat, tw0, nsuperperiod=1)
            err += I5 * weights('i5')

            Je = 2 + I4 / I2
            Jx = 1 - I4 / I2
            Jy = 1

            if Je < 0 or Jx < 0 or Jy < 0:
                err = 100000.0

        if verbose:
            print(f"Run Number: {run_number}/{max_iter}, iteration error: {err}" )
        run_number += 1

        return err

    x = [0.0] * len(vars)
    for i, variable in enumerate(vars):
        if isinstance(variable, list):
            if isinstance(variable[0], Twiss) and isinstance(variable[1], str):
                k = variable[1]
                if k in ['beta_x', 'beta_y']:
                    x[i] = 10.0
                else:
                    x[i] = 0.0
        if isinstance(variable, tuple):
            x[i] = variable[0].k1
        if type(variable) is Quadrupole:
            x[i] = variable.k1
        if type(variable) is Drift:
            x[i] = variable.l
        if isinstance(variable, (RBend, SBend, Bend)):
            x[i] = variable.angle if vary_bend_angle else variable.k1

    print("initial value: x = ", x)
    if method == 'simplex':
        res = fmin(errf, x, xtol=1e-3, maxiter=max_iter, maxfun=max_iter)
    if method == 'cg':
        res = fmin_cg(errf, x, gtol=1.e-5, epsilon=1.e-5, maxiter=max_iter)
    if method == 'bfgs':
        res = fmin_bfgs(errf, x, gtol=1.e-5, epsilon=1.e-5, maxiter=max_iter)
    if method == 'powell':
        res = minimize(errf, x, method='Powell', tol=1.e-5, options={"maxiter": max_iter})
    if method == "diff_evolution":
        variable_limits = [(-5, 5) for _ in x]
        res = differential_evolution(errf, variable_limits, maxiter=max_iter, workers=1)

    return res


def match_matrix(lat, beam, varz, target_matrix):
    def error_func(x):

        for i in range(len(varz)):
            if varz[i].__class__ == Quadrupole:
                varz[i].k1 = x[i]
                varz[i].transfer_map = lat.method.create_tm(varz[i])  # create_transfer_map(varz[i])

        R = lattice_transfer_map(lat, beam.E)[0:2, 0:2]
        # print
        # R
        err = np.linalg.norm(np.abs(R - target_matrix) ** 2)

        # print
        # 'iteration error: ', err
        return err

    x = [0.0] * len(varz)

    for i in range(len(varz)):
        if varz[i].__class__ == Quadrupole:
            x[i] = varz[i].k1

    print("initial value: x = ", x)

    fmin(error_func, x, xtol=1e-8, maxiter=20000, maxfun=20000)


def match_tunes(lat, tw0, quads, nu_x, nu_y, ncells=1, max_iter=1000, tol=1e-5, print_proc=0):
    print("matching start .... ")
    end = Monitor(eid="end")
    lat = MagneticLattice(lat.sequence + [end])
    # tw0.E = lat.energy
    tws = twiss(lat, tw0, nPoints=None)

    nu_x_old = tws[-1].mux / 2 / np.pi * ncells
    nu_y_old = tws[-1].muy / 2 / np.pi * ncells
    # print nu_y, nu_y_old
    strengths1 = [p.k1 for p in quads]

    constr = {end: {'mux': 2 * np.pi * nu_x / ncells, 'muy': 2. * np.pi * nu_y / ncells}, 'periodic': True}
    # print constr
    vars = quads

    match(lat, constr, vars, tws[0], max_iter=max_iter, tol=tol)
    for i, q in enumerate(quads):
        print(q.id, ".k1: before: ", strengths1[i], "  after: ", q.k1)
    lat = MagneticLattice(lat.sequence[:-1])
    tws = twiss(lat, tw0, nPoints=None)
    print("nu_x: before: ", nu_x_old, "after: ", tws[-1].mux / 2 / np.pi * ncells)
    print("nu_y: before: ", nu_y_old, "after: ", tws[-1].muy / 2 / np.pi * ncells)
    print("matching end.")
    return lat


def closed_orbit(lattice, eps_xy=1.e-7, eps_angle=1.e-7, energy=0):
    __author__ = 'Sergey Tomin'

    """
    Searching of initial coordinates (p0) by iteration method.
    For initial conditions p uses exact solution of equation p = M*p + B
    :param lattice: class MagneticLattice
    :param eps_xy: tolerance on coordinates of beam in the start and end of lattice
    :param eps_angle: tolerance on the angles of beam in the start and end of lattice
    :return: class Particle
    """
    R = lattice_transfer_map(lattice, energy)
    smult = SecondOrderMult()

    ME = np.eye(4) - R[:4, :4]
    P = np.dot(np.linalg.inv(ME), lattice.B[:4])

    def errf(x):
        X = np.array([[x[0]], [x[1]], [x[2]], [x[3]], [0], [0]])
        smult.numpy_apply(X, R, lattice.T)
        X += lattice.B
        err = np.sum([1000 * (X[i, 0] - x[i]) ** 2 for i in range(4)])
        return err

    res = fmin(errf, P, xtol=1e-8, maxiter=2e3, maxfun=2.e3)

    return Particle(x=res[0], px=res[1], y=res[2], py=res[3])


def inverse_lattice(lat, phase=180):
    """
    Inverts a MagneticLattice for backtracking purposes.

    :param lat: MagneticLattice - the lattice to be inverted.
    :return: MagneticLattice - the inverted lattice.
    """
    if abs(phase) != 180:
        raise ValueError("phase must be +180 or -180")
    lat_inv = MagneticLattice(lat.sequence[::-1], method=lat.method)
    for elem in lat_inv.sequence:
        if isinstance(elem, Cavity):
            elem.phi += phase  # Adjust cavity phase for inversion
    return lat_inv


def inverse_twiss(tws):
    """
    Inverts the Twiss parameters for backtracking.

    :param tws: Twiss - Twiss object whose parameters need to be inverted.
    :return: Twiss - Twiss object with inverted alpha_x and alpha_y.
    """
    tws_inv = Twiss(tws)
    tws_inv.alpha_x *= -1
    tws_inv.alpha_y *= -1
    return tws_inv


def beam_matching(parray, navi, tws_end, vars, iter=3):
    """
    Matches the beam to desired Twiss parameters at the end of the lattice using
    an iterative approach based on linear tracking.

    :param parray: ParticleArray - particle array at the beginning of the lattice.
    :param navi: Navigator - navigator for the lattice.
    :param tws_end: Twiss - desired Twiss parameters at the end of the lattice.
    :param vars: list - list of adjustable variables (e.g., quadrupoles [q1, q2, q3, ...]).
    :param iter: int - number of iterations for the matching process (default: 3).
    :return: list - optimized variables after matching.
    """
    # Initial envelope based on the particle array
    tws_tmp = get_envelope(parray, bounds=[-2, 2])
    lat = navi.lat
    constr = {
        lat.sequence[-1]: {
            "beta_x": tws_end.beta_x,
            "beta_y": tws_end.beta_y,
            "alpha_x": tws_end.alpha_x,
            "alpha_y": tws_end.alpha_y,
        }
    }

    for i in range(iter):
        # Create a deep copy of the particle array for tracking
        parray_track = deepcopy(parray)

        # Perform linear matching to optimize variables
        res = match(lat, constr, vars, tws_tmp, verbose=False, max_iter=1000, tol=1e-5)

        # Track the beam through the lattice
        navi.reset_position()
        navi.lat = lat
        tws_track, parray_track = track(lat, p_array=parray_track, navi=navi)

        # Calculate Twiss parameters at the end of the lattice
        tws_end_tmp = get_envelope(parray_track, bounds=[-2, 2])

        # Backtrack Twiss parameters using the inverted lattice
        lat_inv = inverse_lattice(lat, phase=+180)
        tws_end_inv = inverse_twiss(tws_end_tmp)
        tws = twiss(lat_inv, tws_end_inv)
        tws_tmp = inverse_twiss(tws[-1])
        lat = inverse_lattice(lat_inv, phase=-180)

    return vars
