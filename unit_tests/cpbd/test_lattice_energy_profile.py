import numpy as np
import pytest

from ocelot.common.globals import m_e_GeV
from ocelot.cpbd.beam import ParticleArray
from ocelot.cpbd.elements import Marker, Quadrupole
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.navi import Navigator
from ocelot.cpbd.physics_proc import LatticeEnergyProfile
from ocelot.cpbd.track import track
from ocelot.cpbd.transformations import RungeKuttaOcelotTM


@pytest.mark.parametrize("shot, design", [(0.099, 0.100), (0.105, 0.100), (0.0007, 0.001)])
def test_change_reference_preserves_each_particle(shot, design):
    beam = ParticleArray(3)
    beam.E = shot
    beam.s = 2.5
    beam.rparticles[:] = [
        [0.001, 0.002, -0.003], [0.02, -0.01, 0.03],
        [-0.002, 0.003, 0.001], [-0.01, 0.02, 0.01],
        [-0.001, 0.0, 0.001], [-0.003, 0.0, 0.005],
    ]
    beam.q_array[:] = [1e-12, 2e-12, 3e-12]
    original = beam.copy()
    process = LatticeEnergyProfile(design)
    process.apply(beam)

    assert beam.E == design
    assert beam.s == original.s
    np.testing.assert_array_equal(beam.q_array, original.q_array)
    np.testing.assert_array_equal(beam.rparticles[[0, 2, 4]], original.rparticles[[0, 2, 4]])
    np.testing.assert_allclose(beam.energies, original.energies, rtol=1e-14, atol=0)
    for new, old in [(beam.px(), original.px()), (beam.py(), original.py()), (beam.pz, original.pz)]:
        np.testing.assert_allclose(new * beam.p0c, old * original.p0c, rtol=1e-14, atol=0)

    referenced = beam.rparticles.copy()
    process.apply(beam)
    np.testing.assert_array_equal(beam.rparticles, referenced)


def test_rescale2energy_applies_a_common_energy_shift():
    beam = ParticleArray(3)
    beam.E = 0.100
    beam.p()[:] = [-0.002, 0.0, 0.003]
    energies = beam.energies
    beam.rescale2energy(0.105)
    np.testing.assert_allclose(beam.energies, energies + 0.005, rtol=1e-14, atol=0)


@pytest.mark.parametrize("shot", [0.099, 0.105])
def test_jitter_through_fixed_quadrupole(shot):
    design = 0.100
    start = Marker()
    quad = Quadrupole(l=0.5, k1=4.0)
    lattice = MagneticLattice((start, quad), method={Quadrupole: RungeKuttaOcelotTM})
    navi = Navigator(lattice)
    navi.add_physics_proc(LatticeEnergyProfile(design), start, start)

    beam = ParticleArray(1)
    beam.E = shot
    x0, slope = 1e-4, 2e-5
    beam.x()[:] = x0
    beam.px()[:] = slope / np.sqrt(1 + slope**2)
    k = np.sqrt(quad.k1 * np.sqrt(design**2 - m_e_GeV**2) / beam.p0c)
    expected_x = x0 * np.cos(k * quad.l) + slope * np.sin(k * quad.l) / k

    _, beam = track(lattice, beam, navi, calc_tws=False, print_progress=False)
    assert beam.E == design
    np.testing.assert_allclose(beam.x(), expected_x, rtol=5e-7, atol=0)


@pytest.mark.parametrize("old, new", [(0.0, 0.1), (0.1, m_e_GeV), (0.1, np.nan)])
def test_invalid_reference_leaves_beam_intact(old, new):
    beam = ParticleArray(1)
    beam.E = old
    beam.rparticles[:, 0] = np.arange(6) * 0.001
    before = beam.rparticles.copy()
    with pytest.raises(ValueError, match="reference energy"):
        LatticeEnergyProfile(new).apply(beam)
    assert beam.E == old
    np.testing.assert_array_equal(beam.rparticles, before)
