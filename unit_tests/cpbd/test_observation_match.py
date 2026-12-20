"""Face-specific optics targets for the object and dictionary matchers."""

from unittest.mock import patch

import numpy as np
import pytest

from ocelot.cpbd.beam import ParticleArray, Twiss
from ocelot.cpbd.elements import Cavity, Drift, Matrix, Quadrupole, SBend
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.match import match, match_beam
from ocelot.cpbd.matcher import MatchProblem
from ocelot.cpbd.navi import Navigator
from ocelot.cpbd.observation import Observation
from ocelot.cpbd.optics import twiss


def _seed() -> Twiss:
    """Start at a waist with nonzero position and phase offsets."""
    return Twiss(E=1., beta_x=1., beta_y=1., s=3., mux=.3, muy=.4)


def test_state_resolves_occurrences_and_preserves_observation_origin() -> None:
    """Distinguish a shared object from a different drift with the same ID."""
    d = Drift(l=2., eid="D")
    other = Drift(l=1., eid="D")
    lat = MagneticLattice([d, other, d])
    state = MatchProblem(lat, _seed()).evaluate()[3]
    assert [t.s for t in state.twisses_at(d)] == [2., 5.]
    assert [t.s for t in state.twisses_at(d.centre)] == [4., 7.]
    assert [t.s for t in state.twisses_at(Observation("D", "centre"))] == [4., 5.5, 7.]
    assert state.twiss_at(d.entrance, occurrence=1).s == 6.
    assert state.twiss_at(d.exit(occurrence=1)).s == 8.
    with pytest.raises(ValueError, match="indices"):
        state.twiss_at(d.centre)
    with pytest.raises(ValueError, match="occurrence"):
        state.twiss_at(d.centre(occurrence=0), occurrence=1)


def test_explicit_and_mixed_targets_use_consistent_phase_and_position() -> None:
    """Keep the same origin at both ends, including a full quadrupole oscillation."""
    q = Quadrupole(l=7., k1=1., eid="Q")
    d = Drift(l=1., eid="D")
    problem = MatchProblem(MagneticLattice([q, d]), _seed())
    problem.target_twiss(q.centre, "mux", 3.8, tol=1e-12)
    problem.target_twiss_delta(q.entrance, q, "mux", 7., tol=1e-12)
    problem.target_periodic_twiss("s", q, d.entrance, tol=1e-12)
    problem.target_phase_advance(q, q.centre, "x", 3.5, tol=1e-12)
    problem.target_phase_advance(q.centre, d.entrance, "x", 3.5, tol=1e-12)
    problem.target_phase_advance(q.centre, q.centre, "x", 0., tol=1e-12)
    problem.target_rmatrix(d.entrance, d.centre, 0, 1, .5)
    problem.target_rmatrix_block(d.centre, d.exit, np.array([[1., .5], [0., 1.]]))
    merit, reports, _, state = problem.evaluate()
    assert merit == 0.
    assert all(report.met for report in reports)
    assert reports[0].details["element"] == "Q.centre"
    assert state.twiss_at(d.entrance).id == "D"
    assert state.twiss_at(d.entrance).mux == pytest.approx(7.3)
    problem.target_phase_advance(q.exit, q.centre, "x", 0.)
    with pytest.raises(ValueError, match="before start"):
        problem.evaluate()


def test_state_distinguishes_coincident_thin_lenses() -> None:
    """Resolve two successive kicks at one longitudinal coordinate."""
    lens = Matrix(eid="Q")
    lens.r[:] = np.eye(6)
    lens.r[1, 0], lens.r[3, 2] = -.5, .5
    lat = MagneticLattice([Drift(l=1.), lens, lens])
    state = MatchProblem(lat, _seed()).evaluate()[3]
    assert [t.alpha_x for t in state.twisses_at(lens.entrance)] == [-1., 0.]
    assert [t.alpha_x for t in state.twisses_at(lens.centre)] == [0., 1.]
    np.testing.assert_array_equal(state.r_matrix(lens.exit(occurrence=0), lens.entrance(occurrence=1)),
                                  np.eye(6))
    assert state.r_matrix(Observation(1, "entrance"), Observation(2, "exit"))[1, 0] == -1.


def test_matrix_starting_inside_an_rf_cavity_uses_local_energy() -> None:
    """Use the beam energy at the selected cavity face in the cached matrix."""
    cavity = Cavity(l=.4, v=.1, phi=30., freq=1.3e9)
    d = Drift(l=1.)
    lat = MagneticLattice([cavity, d])
    seed = _seed()
    state = MatchProblem(lat, seed).evaluate()[3]
    centre = twiss(lat, seed, observations=cavity.centre)[0]
    assert centre.E > seed.E
    expected = lat.transfer_maps(centre.E, start=cavity.centre, stop=d.centre)[1]
    result = state.r_matrix(cavity.centre, d.centre)
    np.testing.assert_allclose(result, expected, rtol=1e-12, atol=1e-15)
    assert state.r_matrix(cavity.centre, d.centre) is result


def test_solve_recovers_entrance_twiss_from_a_drift_centre_measurement() -> None:
    """Fit the entrance ellipse to four known measurements two metres downstream."""
    d = Drift(l=4.)
    seed = Twiss(E=1., beta_x=2.3, alpha_x=.1, beta_y=3.7, alpha_y=.9)
    problem = MatchProblem(MagneticLattice([d]), seed)
    measured = dict(beta_x=4., alpha_x=-1., beta_y=2., alpha_y=0.)
    for field, value in measured.items():
        limits = (1e-6, None) if field.startswith("beta") else None
        problem.vary_twiss(field, limits=limits)
        problem.target_twiss(d.centre, field, value, tol=1e-9)
    result = problem.solve(tol=1e-12)
    assert result.success, result.message
    recovered = [getattr(problem.twiss0, field) for field in measured]
    np.testing.assert_allclose(recovered, [2., 0., 4., 1.], rtol=0., atol=1e-8)
    assert seed.beta_x == 2.3


def test_legacy_match_constraints_select_one_face_and_one_placement() -> None:
    """Evaluate the bend exit once and select only the second drift centre."""
    d, bend = Drift(l=1.), SBend(l=1., angle=.1, e1=.1, e2=.05)
    lat = MagneticLattice([d, bend, d])
    seed = _seed()
    # The second drift centre is at 1.5 L + 1 and the bend exit at L + 1.
    targets = {d.centre(occurrence=1): {"s": 4.}, bend.exit: {"s": 3.}}
    fitted = match(lat, targets, [d], seed, verbose=False, tol=1e-9)
    assert fitted[0] == pytest.approx(2., abs=1e-7)
    with pytest.raises(ValueError, match="indices"):
        match(lat, {d.exit: {"s": 4.}}, [d], seed, verbose=False)


@pytest.mark.parametrize("kind", ["delta", "reference"])
def test_legacy_two_point_constraints_can_reference_observations(kind: str) -> None:
    """Fit the same drift length from a position difference or an alpha offset."""
    d = Drift(l=1.)
    lat = MagneticLattice([d])
    if kind == "delta":
        targets = {"delta": {d.centre: ["s", 0.], d.exit: ["s", 0.], "val": 2., "weight": 1.}}
    else:
        targets = {d.exit: {"alpha_x": ["->", d.centre, -2.]}}
    fitted = match(lat, targets, [d], _seed(), verbose=False, tol=1e-9)
    assert fitted[0] == pytest.approx(4., abs=1e-7)


def test_legacy_two_point_constraint_rejects_a_downstream_reference() -> None:
    """Prevent a fit from silently dropping a reference that has no sample yet."""
    d = Drift(l=1., eid="D")
    targets = {d.centre: {"alpha_x": ["->", d.exit, 1.]}}
    with pytest.raises(ValueError, match=r"D.exit must precede D.centre"):
        match(MagneticLattice([d]), targets, [d], _seed(), verbose=False)


@pytest.fixture
def particles() -> ParticleArray:
    """Provide a symmetric bunch with unit transverse beta at a waist."""
    bunch = ParticleArray(12)
    bunch.E = 1.
    bunch.q_array[:] = 1e-12
    bunch.rparticles[:] = 1e-5 * np.c_[np.eye(6), -np.eye(6)]
    return bunch


def test_beam_match_keeps_slice_bounds_separate_from_optimizer_limits(particles: ParticleArray) -> None:
    """Evaluate one trial with a sliced envelope and a negative alpha offset."""
    d = Drift(l=1.)
    lat = MagneticLattice([d])
    targets = {d.exit: {"alpha_x": ["->", d.centre, -1.]}}
    # Inspect the objective without running the stochastic optimizer.
    with patch("ocelot.cpbd.match.differential_evolution") as optimizer:
        match_beam(lat, targets, [d], particles, Navigator(lat), verbose=False,
                   bounds=(-1., 1.), method="diff_evolution")
    objective, limits = optimizer.call_args.args
    assert limits == [(-5, 5)]
    # In a 2 m drift the horizontal alpha changes from -1 to -2.
    assert objective(np.array([2.])) == pytest.approx(0., abs=1e-20)


def test_beam_match_measures_at_exact_faces_and_preserves_navigator(particles: ParticleArray) -> None:
    """Use transient envelope probes to distinguish two thin kicks during fitting."""
    d = Drift(l=1.)
    lens = Matrix()
    lens.r[:] = np.eye(6)
    lens.r[1, 0] = -.5
    lat = MagneticLattice([d, lens, lens])
    nav = Navigator(lat)
    # At L = 2 the bunch has beta_x = 5 and alpha_x = -2 before the lenses.
    # Each thin lens increases alpha_x by 2.5 at the same s.
    targets = {d.centre: {"alpha_x": -1.},
               lens.exit(occurrence=0): {"alpha_x": .5},
               lens.exit(occurrence=1): {"alpha_x": 3.}}
    fitted = match_beam(lat, targets, [d], particles, nav, verbose=False)
    assert fitted[0] == pytest.approx(2., abs=1e-3)
    assert nav.z0 == 0.
    assert not nav.get_phys_procs()
    assert not nav.ref_process_table.proc_list
