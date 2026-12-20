"""Existing CPBD conventions when callers supply plain elements as boundaries."""

import numpy as np
import pytest

from ocelot.common.globals import m_e_GeV
from ocelot.cpbd.beam import ParticleArray, Twiss
from ocelot.cpbd.elements import (
    Aperture, Cavity, Drift, Hcor, Marker, Matrix, Quadrupole, SBend, Sextupole, Undulator,
)
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.match import match, match_beam
from ocelot.cpbd.matcher import MatchProblem
from ocelot.cpbd.navi import Navigator
from ocelot.cpbd.optics import trace_z, twiss
from ocelot.cpbd.physics_proc import EmptyProc
from ocelot.cpbd.sc import LSC
from ocelot.cpbd.track import ParameterScanner
from ocelot.cpbd.transformations import SecondTM
from ocelot.utils.section_track import SectionTrack


def _seed():
    return Twiss(E=1., beta_x=2., beta_y=4., alpha_y=1.)


@pytest.mark.parametrize("first, last, expected", [
    (1, 2, [1., 3.]), (2, 2, [2.]), (None, 1, [4., 5.]), (2, None, [2., 10.]),
])
def test_whole_element_ranges_include_both_ends(first, last, expected):
    cell = [Drift(l=length, eid=f"D{i}") for i, length in enumerate([4., 1., 2., 8.])]
    lat = MagneticLattice(cell)
    start = cell[first] if first is not None else None
    stop = cell[last] if last is not None else None
    part = MagneticLattice(cell, start=start, stop=stop)
    selected = cell[first:None if last is None else last + 1]
    assert part.sequence == lat.get_sequence_part(start, stop) == selected
    rows = lat.print_sequence(start, stop)[1:]
    assert [row.split()[0] for row in rows] == [e.id for e in selected]
    assert [float(row.split()[-1]) for row in rows] == expected
    assert [t.s for t in twiss(part, _seed())] == [0., *expected]

    _, r, _ = lat.transfer_maps(1., start=start, stop=stop)
    _, steps, _, s = lat.transfer_maps(1., start=start, stop=stop, output_at_each_step=True)
    assert s == expected
    np.testing.assert_allclose([step[0, 1] for step in steps], expected)
    np.testing.assert_allclose(r, steps[-1])


def test_reused_drift_between_unique_boundaries_with_the_same_id():
    d = Drift(l=1., eid="D")
    q1 = Quadrupole(l=.25, k1=0., eid="Q")
    q2 = Quadrupole(l=.5, k1=0., eid="Q")
    screen = Marker(eid="S")
    lat = MagneticLattice([d, q1, d, q2, screen])
    assert lat.find_element_indices(d) == [0, 2]
    assert lat.get_sequence_part(q1, q2) == [q1, d, q2]
    assert lat.transfer_maps(1., start=q1, stop=q2)[1][0, 1] == pytest.approx(1.75)
    _, _, _, state = MatchProblem(lat, _seed()).evaluate()
    assert state.twiss_at(d, occurrence=1).s == pytest.approx(2.25)
    for start, stop in [(q1, d), (d, screen), (q2, q1), (q1, Marker(eid="S"))]:
        with pytest.raises(ValueError):
            lat.transfer_maps(1., start=start, stop=stop)
        with pytest.raises(ValueError):
            state.r_matrix(start, stop)


def test_same_bend_as_both_endpoints_includes_each_edge_once():
    bend = SBend(l=1., angle=.2, e1=.03, e2=.07)
    lat = MagneticLattice([Drift(l=2.), bend, Drift(l=4.)])
    _, matrices, _, positions = lat.transfer_maps(1., start=bend, stop=bend, output_at_each_step=True)
    # Vertical motion in the sector body is a drift. Both edges focus.
    entrance = np.array([[1., 0.], [-.2 * np.tan(.03), 1.]])
    body = np.array([[1., 1.], [0., 1.]])
    exit_edge = np.array([[1., 0.], [-.2 * np.tan(.07), 1.]])
    assert positions == [0., 1., 1.]
    np.testing.assert_allclose([m[2:4, 2:4] for m in matrices],
                               [entrance, body @ entrance, exit_edge @ body @ entrance], atol=1e-14)
    points = twiss(lat, _seed(), attach2elem=[bend])
    assert [t.s for t in points] == [0., 2., 2., 3., 3., 7.]
    assert bend.tws is points[4]
    assert trace_z(lat, _seed(), [3.])[0].alpha_y == pytest.approx(points[4].alpha_y)


def test_twiss_preserves_thin_steps_while_trace_z_reports_the_last_state():
    lens = Matrix(eid="Q")
    lens.r[:] = np.eye(6)
    lens.r[1, 0], lens.r[3, 2] = -.5, .5
    lat = MagneticLattice([Drift(l=2.), lens, lens, Drift(l=2.)])
    seed = _seed()
    seed.s = 5.
    points = twiss(lat, seed)
    assert [t.s for t in points] == [5., 7., 7., 7., 9.]
    np.testing.assert_allclose([t.alpha_x for t in points[1:4]], [-1., 1., 3.])
    samples = trace_z(lat, seed, [2., 0., 2.])
    np.testing.assert_allclose([t.alpha_x for t in samples], [3., 0., 3.])
    samples[0].alpha_x = 10.
    assert samples[2].alpha_x == pytest.approx(3.)
    assert (seed.s, seed.alpha_x) == (5., 0.)


def test_segment_energy_is_local_but_matcher_includes_upstream_acceleration():
    cavity = Cavity(l=.5, v=.1, phi=0., freq=1.3e9)
    drift = Drift(l=2.)
    lat = MagneticLattice([cavity, drift])
    seed = Twiss(E=.1, beta_x=2., beta_y=3.)
    _, _, _, state = MatchProblem(lat, seed).evaluate()
    r_local = lat.transfer_maps(energy=.1, start=drift, stop=drift)[1]
    r_match = state.r_matrix(drift, drift)
    for r, energy in [(r_local, .1), (r_match, .2)]:
        expected = np.eye(6)
        expected[0, 1] = expected[2, 3] = 2.
        expected[4, 5] = -2. / ((energy / m_e_GeV)**2 - 1.)
        np.testing.assert_allclose(r, expected, rtol=1e-12, atol=1e-15)


def test_polynomial_map_includes_feeddown_while_design_twiss_propagates_as_a_drift():
    kick = Hcor(angle=.001)
    sext = Sextupole(l=.2, k2=10.)
    lat = MagneticLattice([kick, Drift(l=1.), sext], method={"global": SecondTM})
    seed = _seed()
    _, r, _ = lat.transfer_maps(seed.E)
    # Integrated linear focusing from the steering offset x(s) = angle * (1 + s).
    assert r[1, 0] == pytest.approx(-sext.k2 * kick.angle * (sext.l + sext.l**2 / 2))
    design = twiss(lat, seed)[-1]
    assert design.beta_x == pytest.approx(2. + 1.2**2 / 2.)
    assert design.alpha_x == pytest.approx(-1.2 / 2.)
    _, _, _, state = MatchProblem(lat, seed).evaluate()
    assert state.twiss_at(sext).beta_x == pytest.approx(design.beta_x)
    np.testing.assert_allclose(state.r_matrix(kick, sext), r)


def test_matcher_twiss_targets_use_exits_but_matrix_targets_include_start():
    a, b = Drift(l=1., eid="D"), Drift(l=2., eid="D")
    problem = MatchProblem(MagneticLattice([a, b]), _seed())
    problem.target_twiss(a, "alpha_x", -.5, tol=1e-12)
    problem.target_twiss_delta(a, b, "alpha_x", -1., tol=1e-12)
    problem.target_rmatrix(a, b, i=0, j=1, value=3., tol=1e-12)
    problem.target_phase_advance(a, b, "x", np.arctan2(3., 2.), tol=1e-12)
    merit, reports, _, state = problem.evaluate()
    assert not state.failed
    assert merit == 0.
    assert all(report.met for report in reports)


def test_legacy_match_applies_a_shared_drift_constraint_at_both_occurrences():
    d = Drift(l=1.)
    lat = MagneticLattice([d, d])
    seed = Twiss(E=1., beta_x=1., beta_y=1.)
    # Minimize (3 - L)^2 + (3 - 2L)^2 for the two drift exits.
    fitted = match(lat, {d: {"alpha_x": -3.}}, [d], seed, verbose=False, tol=1e-9)
    assert fitted[0] == pytest.approx(1.8, abs=1e-7)


def test_legacy_match_counts_each_map_of_a_bend():
    d = Drift(l=1.)
    bend = SBend(l=1., angle=.1, e1=.1, e2=.05)
    lat = MagneticLattice([d, bend])
    # The three maps end at L, L + 1 and L + 1. Their squared errors
    # relative to s = 2 are minimized at L = 4/3.
    fitted = match(lat, {bend: {"s": 2.}}, [d], _seed(), verbose=False, tol=1e-9)
    assert fitted[0] == pytest.approx(4. / 3., abs=1e-7)


def test_legacy_match_beam_samples_at_the_entrance_of_a_thick_element():
    d, target = Drift(l=1.), Drift(l=.5)
    lat = MagneticLattice([d, target])
    particles = ParticleArray(12)
    particles.E = 1.
    particles.q_array[:] = 1e-12
    particles.rparticles[:] = 1e-5 * np.c_[np.eye(6), -np.eye(6)]
    fitted = match_beam(lat, {target: {"s": 2.}}, [d], particles, Navigator(lat), verbose=False)
    assert fitted[0] == pytest.approx(2., abs=1e-3)


@pytest.mark.parametrize("batch", [False, True])
def test_navigator_bounds_use_entrances_and_keep_same_element_kicks(batch):
    start, stop = Drift(l=1., eid="D"), Drift(l=2., eid="D")
    nav = Navigator(MagneticLattice([Drift(l=.25), start, stop]))
    interval, kick = EmptyProc(), EmptyProc()
    if batch:
        nav.add_physics_processes([interval, kick], [start, stop], [stop, stop])
    else:
        nav.add_physics_proc(interval, start, stop)
        nav.add_physics_proc(kick, stop, stop)
    assert (interval.s_start, interval.s_stop) == (.25, 1.25)
    assert (kick.s_start, kick.s_stop) == (1.25, 1.25)
    assert nav.process_table.kick_proc_list == [kick]


@pytest.mark.parametrize("first, last, expected", [
    (None, None, [0, 1, 2]), (1, None, [1, 2]), (None, 1, [0]),
    (1, 2, [1]), (1, 1, []), (2, 1, []),
])
def test_aperture_range_uses_identity_and_excludes_stop(first, last, expected):
    d = Drift(l=1.)
    apertures = [Aperture(xmax=.001, ymax=.002, eid="A", type=shape)
                 for shape in ("rect", "ellipt", "rect")]
    nav = Navigator(MagneticLattice([apertures[0], d, apertures[1], d, apertures[2]]))
    start = apertures[first] if first is not None else None
    stop = apertures[last] if last is not None else None
    nav.activate_apertures(start=start, stop=stop)
    assert [proc.start_elem for proc in nav.get_phys_procs()] == [apertures[i] for i in expected]


@pytest.mark.parametrize("boundary", ["start", "stop"])
@pytest.mark.parametrize("missing", [False, True])
def test_aperture_activation_rejects_repeated_or_missing_boundaries(boundary, missing):
    d = Drift(l=1., eid="D")
    nav = Navigator(MagneticLattice([Aperture(), d, Aperture(), d]))
    element = Drift(l=1., eid="D") if missing else d
    message = "not present" if missing else r"indices \[1, 3\]"
    with pytest.raises(ValueError, match=message):
        nav.activate_apertures(**{boundary: element})
    assert not nav.get_phys_procs()


def test_ambiguous_aperture_leaves_registered_processes_unchanged():
    marker = Marker()
    shared = Aperture(xmax=.002)
    nav = Navigator(MagneticLattice([shared, marker, Aperture(xmax=.001), shared]))
    existing = EmptyProc()
    nav.add_physics_proc(existing, marker, marker)

    # One occurrence is outside the range, but the kick needs a unique position.
    with pytest.raises(ValueError, match=r"indices \[0, 3\]"):
        nav.activate_apertures(start=marker)
    assert nav.get_phys_procs() == [existing]
    assert nav.process_table.kick_proc_list == [existing]
    nav.reset_position()
    assert [proc.start_elem for proc in nav.get_phys_procs()] == [marker]


def test_reused_aperture_outside_the_selected_range_is_ignored():
    shared = Aperture(eid="A")
    selected = Aperture(eid="A")
    stop = Marker()
    nav = Navigator(MagneticLattice([shared, selected, stop, shared]))

    nav.activate_apertures(start=selected, stop=stop)
    assert [proc.start_elem for proc in nav.get_phys_procs()] == [selected]


def test_section_process_uses_the_same_entrances_as_navigator(tmp_path):
    a, b = Drift(l=.5), Drift(l=1.)
    section = SectionTrack(data_dir=tmp_path)
    section.lattice = MagneticLattice([Drift(l=.25), a, b])
    process = EmptyProc()
    section.add_physics_process(process, a, b)
    section.init_navigator()
    assert (process.s_start, process.s_stop) == (.25, .75)


def test_lsc_profile_at_a_finite_stop_extends_beyond_the_scheduled_interval():
    start = Drift(l=1.)
    stop = Undulator(lperiod=.04, nperiods=10, Kx=2.)
    nav = Navigator(MagneticLattice([Drift(l=.5), start, stop]))
    proc = LSC()
    nav.add_physics_proc(proc, start, stop)
    assert (proc.s_start, proc.s_stop) == (.5, 1.5)
    # LSC prepares a profile including the stop element. Navigator still
    # stops applying the process at that element's entrance.
    np.testing.assert_allclose(proc.K_s_func([1., 1.7]), [0., 2.])


def test_scanner_rejects_an_ambiguous_marker_in_a_copied_lattice():
    marker = Marker(eid="M")
    nav = Navigator(MagneticLattice([marker, Drift(l=1.), marker]))
    scanner = ParameterScanner(nav, [1.], ParticleArray(1), markers=[marker])
    with pytest.raises(ValueError, match="indices"):
        scanner.generate_unique_navigators_with_parray0s()
