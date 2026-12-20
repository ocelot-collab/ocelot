"""Tracking and process scheduling at explicit element faces."""

from pathlib import Path

import numpy as np
import pytest

from ocelot.cpbd.beam import ParticleArray
from ocelot.cpbd.csr import CSR
from ocelot.cpbd.elements import Aperture, Bend, Drift, Hcor, Marker, Matrix, Undulator
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.navi import Navigator
from ocelot.cpbd.observation import Observation
from ocelot.cpbd.physics_proc import CopyBeam, EmptyProc
from ocelot.cpbd.sc import LSC
from ocelot.cpbd.track import ParameterScanner, track
from ocelot.utils.section_track import SectionTrack


def _track(nav: Navigator) -> ParticleArray:
    """Track a single 1 GeV test particle with an initial horizontal offset of 1 mm."""
    p = ParticleArray(1)
    p.E = 1.
    p.rparticles[0, 0] = .001
    track(nav.lat, p, nav, print_progress=False, calc_tws=False)
    return p


@pytest.mark.parametrize("ends", ["thin", "drifts", "at_start"])
def test_point_processes_follow_thin_maps_in_lattice_order(ends: str) -> None:
    """Observe consecutive thin kicks in map order, regardless of registration order."""
    kick = Hcor(angle=.001)
    cell = [kick, kick]
    points = [kick.exit(occurrence=1), kick.entrance(occurrence=0), Observation(1, "centre")]
    expected = [.002, 0., .002]
    if ends == "at_start":
        cell.append(Drift(l=1.))
    if ends == "drifts":
        d = Drift(l=1.)
        cell = [d, kick, kick, d]
        points.extend([d.exit(occurrence=0), d.entrance(occurrence=1)])
        expected = [.002, 0., .001, 0., .002]
    nav = Navigator(MagneticLattice(cell))
    nav.add_physics_processes([CopyBeam() for _ in points], points, points)
    for _ in range(2):
        copies = list(nav.get_phys_procs())
        assert _track(nav).px()[0] == pytest.approx(.002)
        np.testing.assert_allclose([proc.parray.px()[0] for proc in copies], expected)
        assert all(proc.start_elem is cell[proc.indx0] for proc in copies)
        nav.reset_position()


def test_jump_to_distinguishes_thin_entrance_and_exit_at_line_end() -> None:
    """Resume at a chosen thin exit without repeating upstream maps or dropping later kicks."""
    d, kick = Drift(l=1.), Hcor(angle=.001)
    nav = Navigator(MagneticLattice([d, kick, kick]))
    points = [kick.entrance(occurrence=0), kick.exit(occurrence=0), kick.exit(occurrence=1)]
    nav.add_physics_processes([CopyBeam() for _ in points], points, points)
    nav.jump_to(points[1])
    middle, last = nav.get_phys_procs()
    assert _track(nav).px()[0] == pytest.approx(.001)
    assert middle.parray.px()[0] == 0.
    assert last.parray.px()[0] == pytest.approx(.001)
    nav.jump_to(points[-1])
    last, = nav.get_phys_procs()
    assert _track(nav).px()[0] == 0.
    assert last.parray is not None


def test_jump_to_centre_tracks_only_remaining_distance() -> None:
    """Resume halfway through the second occurrence of a repeated drift."""
    d = Drift(l=1.)
    nav = Navigator(MagneticLattice([d, d]))
    nav.jump_to(d.centre(occurrence=1))
    assert (nav.n_elem, nav.z0, nav.sum_lengths) == (1, 1.5, 1.)
    assert _track(nav).s == pytest.approx(.5)


def test_point_at_end_is_not_skipped_by_roundoff_in_unit_steps() -> None:
    """Keep both probes at the line end after ten floating-point steps of 0.1 m."""
    d, kick = Drift(l=1.), Hcor(angle=.001)
    nav = Navigator(MagneticLattice([d, kick]), unit_step=.1)
    nav.add_physics_proc(EmptyProc(), d.entrance, d.exit)
    before, after = CopyBeam(), CopyBeam()
    nav.add_physics_proc(before, kick.entrance, kick.entrance)
    nav.add_physics_proc(after, kick.exit, kick.exit)
    _track(nav)
    assert before.parray is not None and after.parray is not None
    assert before.parray.px()[0] == 0.
    assert after.parray.px()[0] == pytest.approx(.001)


def test_centre_intervals_use_distances_and_keep_the_actual_elements() -> None:
    """Check integration lengths between two placements of the same drift."""
    d = Drift(l=1., eid="D")
    nav = Navigator(MagneticLattice([d, d]), unit_step=.3)
    proc = EmptyProc()
    nav.add_physics_proc(proc, d.centre(occurrence=0), Observation("D", "centre", occurrence=1))
    assert (proc.indx0, proc.indx1) == (0, 1)
    assert (proc.s_start, proc.s_stop) == (.5, 1.5)
    assert proc.start_elem is proc.end_elem is d
    applied = [(nav.z0, step) for _, _, procs, steps in nav.get_next_step()
               for p, step in zip(procs, steps) if p is proc]
    np.testing.assert_allclose(np.asarray(applied), [(.8, .3), (1.1, .3), (1.4, .3), (1.5, .1)])


def test_full_element_interval_stops_before_a_colocated_thin_map(tmp_path: Path) -> None:
    """Finish a distributed process at the drift exit before the following kick."""
    d, kick = Drift(l=.8), Hcor(angle=.001)
    section = SectionTrack(data_dir=tmp_path)
    section.lattice = MagneticLattice([d, kick])
    proc = CopyBeam()
    section.add_physics_process(proc, d.entrance, d.exit)
    section.init_navigator()
    assert proc not in section.navigator.process_table.kick_proc_list
    assert _track(section.navigator).px()[0] == pytest.approx(.001)
    assert proc.parray is not None
    assert proc.parray.px()[0] == 0.
    assert proc.parray.s == pytest.approx(.8)


def test_invalid_observations_leave_processes_unregistered() -> None:
    """Reject ambiguous, reversed, unavailable and out-of-range points without side effects."""
    d, lump = Drift(l=1.), Matrix(l=1.)
    nav = Navigator(MagneticLattice([d, d, lump]))
    for start, stop in [(d.centre, lump.exit), (lump.exit, lump.entrance),
                        (lump.centre, lump.exit), (d.exit(occurrence=2), lump.exit)]:
        with pytest.raises(ValueError):
            nav.add_physics_proc(EmptyProc(), start, stop)
    assert not nav.get_phys_procs()


def test_activation_selects_the_requested_aperture_occurrence() -> None:
    """Require an explicit placement when reusing one aperture."""
    shared = Aperture(xmax=.002)
    nav = Navigator(MagneticLattice([shared, Drift(l=1.), shared, Marker()]))
    with pytest.raises(ValueError):
        nav.activate_apertures()
    nav.activate_apertures(start=shared.entrance(occurrence=1), stop=shared.exit(occurrence=1))
    proc, = nav.get_phys_procs()
    assert proc.indx0 == 2 and proc.s_start == 1.
    assert proc.start_elem is shared


def test_aperture_selection_with_explicit_centres() -> None:
    """Select only apertures between the requested centres and reject reversed faces."""
    d, ap1, ap2 = Drift(l=1.), Aperture(), Aperture()
    nav = Navigator(MagneticLattice([d, ap1, d, ap2]))
    with pytest.raises(ValueError, match="precedes"):
        nav.activate_apertures(ap1.exit, ap1.entrance)
    assert not nav.get_phys_procs()
    nav.activate_apertures(d.centre(occurrence=0), d.centre(occurrence=1))
    proc, = nav.get_phys_procs()
    assert proc.start_elem is ap1


def test_scanner_keeps_requested_faces_in_copied_lattice() -> None:
    """Preserve snapshot labels and locations when a scanner deep-copies the lattice."""
    d = Drift(l=1., eid="D")
    nav = Navigator(MagneticLattice([d, Hcor(angle=.002), d]))
    markers = [d.centre(occurrence=i) for i in range(2)]
    scanner = ParameterScanner(nav, [1.], ParticleArray(1), markers=iter(markers))
    (copied,), _ = scanner.generate_unique_navigators_with_parray0s()
    first, second = copied.get_phys_procs()
    assert [first.name, second.name] == [m.id for m in markers]
    assert scanner.markers == markers
    assert first.start_elem is second.start_elem is copied.lat.sequence[0]
    assert first.start_elem is not d
    _track(copied)
    np.testing.assert_allclose([first.parray.x()[0], second.parray.x()[0]], [.001, .002])


def test_lsc_profile_preserves_undulator_location_with_centre_bounds() -> None:
    """Measure the undulator profile in lattice coordinates after a centre cut and reset."""
    d, und = Drift(l=1.), Undulator(lperiod=.04, nperiods=10, Kx=2.)
    nav = Navigator(MagneticLattice([d, und, d]))
    nav.add_physics_proc(LSC(), d.centre(occurrence=0), d.centre(occurrence=1))
    nav.reset_position()
    proc, = nav.get_phys_procs()
    np.testing.assert_allclose(proc.K_s_func([.8, 1.2, 1.6]), [0., 2., 0.])


def test_lsc_profile_excludes_an_undulator_at_an_explicit_stop_entrance() -> None:
    """Exclude the downstream field when a profile ends at the undulator entrance."""
    d, und = Drift(l=1.), Undulator(lperiod=.04, nperiods=10, Kx=2.)
    nav = Navigator(MagneticLattice([d, und]))
    proc = LSC()
    nav.add_physics_proc(proc, d, und.entrance)
    assert not proc._is_undul_in_beam_line
    assert callable(proc.K_s_func)
    assert proc.K_s_func(d.l) == 0.


@pytest.mark.parametrize("rk", [False, True])
def test_csr_trajectory_uses_only_selected_halves_of_bends(rk: bool) -> None:
    """Compare the accumulated deflection of two half bends to one full bend."""
    bend = Bend(l=.5, angle=.1)
    nav = Navigator(MagneticLattice([bend, bend]))
    proc = CSR(energy=.13, rk_traj=rk, traj_step=.005)
    nav.add_physics_proc(proc, bend.centre(occurrence=0), bend.centre(occurrence=1))
    assert proc.z_csr_start == .25
    assert proc.csr_traj[0, -1] == pytest.approx(.5)
    np.testing.assert_allclose(proc.csr_traj[4:, -1], [-np.sin(.1), 0., np.cos(.1)], atol=1e-11)


def test_csr_second_half_of_undulator_has_local_lattice_coordinates() -> None:
    """Start the trajectory and its tangent frame at the undulator centre."""
    und = Undulator(lperiod=.04, nperiods=3, Kx=2.)
    nav = Navigator(MagneticLattice([und, Marker()]))
    proc = CSR(energy=.13, traj_step=.001)
    nav.add_physics_proc(proc, und.centre, und.exit)
    assert proc.z_csr_start == pytest.approx(.06)
    assert proc._trajectory_lattice_s[-1] == pytest.approx(.06)
    assert proc.csr_traj[0, -1] > .06
    np.testing.assert_allclose(proc.csr_traj[4:, 0], [0., 0., 1.], atol=1e-14)
