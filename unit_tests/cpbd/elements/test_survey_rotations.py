import numpy as np
import pytest

from ocelot.cpbd.elements import Drift, Multipole, SBend, SRot, YRot
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.cpbd.transformations.transfer_map import TransferMap


@pytest.mark.parametrize("angle", [-0.31, 0., 0.31])
@pytest.mark.parametrize("rotation", [SRot, YRot])
def test_survey_rotation_and_drift(rotation, angle):
    length = 2.4
    lattice = MagneticLattice([rotation(angle), Drift(l=length)])
    mid, end = lattice.survey()

    theta, psi = (0., angle) if rotation is SRot else (-angle, 0.)
    for point in (mid[1], end[1]):
        assert point["S"] == 0.
        np.testing.assert_array_equal(point["r_end"], np.zeros(3))
        np.testing.assert_allclose([point["THETA"], point["PHI"], point["PSI"]],
                                   [theta, 0., psi], atol=1e-15)
    np.testing.assert_allclose(end[-1]["r_end"], length * np.array([np.sin(theta), 0., np.cos(theta)]))
    assert end[-1]["S"] == length


def test_consecutive_rotations_use_local_axes_after_a_bend():
    angle, length = 0.23, 1.8
    lattice = MagneticLattice([SBend(l=1.2, angle=0.4), SRot(np.pi / 2), YRot(angle),
                               SRot(-np.pi / 2), Drift(l=length)])
    _, end = lattice.survey(psi0=0.37)
    bend_exit = end[1]
    # The two quarter rolls turn YRot into a rotation about the bend's local x axis.
    c, s = np.cos(angle), np.sin(angle)
    expected_frame = bend_exit["W"] @ np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])
    np.testing.assert_allclose(end[-1]["W"], expected_frame, atol=1e-15)
    np.testing.assert_allclose(end[-1]["r_end"], bend_exit["r_end"] + length * expected_frame[:, 2])


@pytest.mark.parametrize("rotation", [SRot, YRot])
@pytest.mark.parametrize("method", [TransferMap, SecondTM])
def test_survey_rotations_have_identity_particle_maps(rotation, method):
    element = rotation(angle=0.27)
    element.set_tm(method)
    coordinates = np.arange(1., 13.).reshape(6, 2) * 0.001
    tracked = coordinates.copy()
    element.apply(tracked, energy=0.8)
    np.testing.assert_array_equal(tracked, coordinates)


@pytest.mark.parametrize("angle", [-0.24, 0.24])
def test_thin_normal_dipole_followed_by_drift(angle):
    length = 3.2
    lattice = MagneticLattice([Multipole(kn=[angle, 0.]), Drift(l=length)])
    mid, end = lattice.survey()
    for point in (mid[1], end[1]):
        assert point["S"] == 0.
        np.testing.assert_array_equal(point["r_end"], np.zeros(3))
        assert point["THETA"] == pytest.approx(-angle)
    assert end[-1]["THETA"] == pytest.approx(-angle)
    assert end[-1]["S"] == length
    np.testing.assert_allclose(end[-1]["r_end"], [-length * np.sin(angle), 0., length * np.cos(angle)])


@pytest.mark.parametrize("dipole, angle, bend_plane", [
    (-0.2, -0.2, 0.),
    (0.2j, 0.2, -np.pi / 2),
    (0.3 + 0.4j, 0.5, -np.arctan2(0.4, 0.3)),
])
def test_tilted_multipole_dipole_matches_sbend_exit_frame(dipole, angle, bend_plane):
    tilt = 0.39
    thin = Multipole(kn=[dipole, 1.], tilt=tilt, dtilt=-0.13, dx=0.002, dy=-0.001)
    bend = SBend(l=1., angle=angle, tilt=tilt + bend_plane)
    _, expected_frame, _, _ = bend.get_transfer_geometry()

    displacement, frame, mid_displacement, mid_frame = thin.get_transfer_geometry()
    for position in (displacement, mid_displacement):
        np.testing.assert_array_equal(position, np.zeros(3))
    for axes in (frame, mid_frame):
        np.testing.assert_allclose(axes, expected_frame, atol=1e-15)


def test_pure_quadrupole_multipole_preserves_survey_frame():
    lattice = MagneticLattice([Multipole(kn=[0., 1.5], tilt=0.42)])
    mid, end = lattice.survey(theta0=0.21, psi0=-0.34)
    for point in (mid[-1], end[-1]):
        np.testing.assert_array_equal(point["W"], point["W_start"])
        np.testing.assert_array_equal(point["r_end"], point["r_start"])
