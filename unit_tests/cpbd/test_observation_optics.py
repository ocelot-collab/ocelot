"""Transport at named element faces, including co-located kicks and RF edges."""

from typing import Literal

import numpy as np
import pandas as pd
import pytest

from ocelot.cpbd.beam import Particle, Twiss
from ocelot.cpbd.elements import Cavity, Drift, Hcor, Matrix, Quadrupole, SBend, Sextupole
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.optics import Observation, lattice_transfer_map, periodic_twiss, trace_obj, trace_z, twiss
from ocelot.cpbd.transformations import SecondTM


def _values(t: Twiss) -> list[float]:
    """Collect position, energy, ellipse, phase, dispersion and orbit for comparison."""
    return [t.s, t.E, t.beta_x, t.alpha_x, t.beta_y, t.alpha_y, t.mux, t.muy,
            t.Dx, t.Dxp, t.Dy, t.Dyp, t.x, t.xp, t.y, t.yp, t.tau, t.p]


def test_coincident_observations_preserve_order_identity_and_seed() -> None:
    """Distinguish both thin lenses at s = 9 m and return independent copies."""
    lens = Matrix(eid="Q")
    lens.r[:] = np.eye(6)
    lens.r[1, 0], lens.r[3, 2] = -.5, .5
    drift = Drift(l=2., eid="D")
    screen = Drift(l=2., eid="D")
    line = MagneticLattice([drift, lens, lens, screen])
    seed = Twiss(E=1., beta_x=2., beta_y=4., alpha_y=1., s=7., mux=.2)
    where = [lens.centre(occurrence=1), Observation(1, "entrance"), lens.exit(occurrence=0),
             Observation("Q", "entrance", occurrence=0), screen.entrance, drift]

    points = twiss(line, seed, observations=iter(where))
    assert [t.id for t in points] == ["Q", "Q", "Q", "Q", "D", "D"]
    assert [t.s for t in points] == [9.] * len(where)
    expected = [[4., -1., 2., 0.], [4., 1., 2., -1.], [4., 3., 2., -2.]]
    np.testing.assert_allclose([_values(t)[2:6] for t in points],
                               [expected[i] for i in [2, 0, 1, 0, 2, 0]], atol=1e-12)
    np.testing.assert_allclose([_values(t) for t in trace_z(line, seed, where)], [_values(t) for t in points])
    points[1].beta_x = 77.
    assert points[3].beta_x == twiss(line, seed, observations=where[1])[0].beta_x == 4.
    assert (seed.beta_x, seed.s, seed.mux) == (2., 7., .2)
    assert not hasattr(lens, "tws")


@pytest.mark.parametrize("elem", [
    SBend(l=1., angle=.2, e1=.04, e2=-.08, k1=.3),
    Cavity(l=1., v=.06, phi=32., freq=1.3e9, vxx_up=.3, vxx_down=-.1),
])
@pytest.mark.parametrize("reference", [None, Particle(x=.001, tau=.0001)])
def test_faces_match_independent_dense_trace_across_edges_and_acceleration(
    elem: SBend | Cavity, reference: Particle | None,
) -> None:
    """Compare design and orbit samples at three faces against a uniform grid."""
    line = MagneticLattice([elem])
    seed = Twiss(E=.1, beta_x=2., beta_y=3., alpha_x=.4, alpha_y=-.5, mux=.3, muy=.1,
                 Dx=.11, Dxp=-.03, Dy=-.02, Dyp=.01, s=4.)
    active = tuple(elem.tms)
    dense = twiss(line, seed, nPoints=33, reference_orbit=reference)
    points = twiss(line, seed, observations=[elem.exit, elem.centre, elem.entrance], reference_orbit=reference)
    np.testing.assert_allclose([_values(t) for t in points],
                               [_values(dense[i]) for i in [32, 16, 0]], atol=1e-12)
    assert tuple(elem.tms) == active


@pytest.mark.parametrize("k1, plane", [(1., "mux"), (-1., "muy")])
@pytest.mark.parametrize("reference", [None, Particle()])
def test_sparse_observations_resolve_full_oscillations(
    k1: float, plane: Literal["mux", "muy"], reference: Particle | None,
) -> None:
    """Recover the full 7 rad advance even when only the exit is requested."""
    q = Quadrupole(l=7., k1=k1)
    d = Drift(l=.5)
    line = MagneticLattice([q, d])
    seed = Twiss(E=1., beta_x=1., beta_y=1., mux=.3, muy=.3)
    exit_only, = twiss(line, seed, observations=q.exit, reference_orbit=reference)
    assert getattr(exit_only, plane) == pytest.approx(7.3)
    frame = twiss(line, seed, observations=[d.exit, q.centre, q.exit], reference_orbit=reference, return_df=True)
    assert isinstance(frame, pd.DataFrame)
    np.testing.assert_allclose(frame[plane], [7.3 + np.arctan(.5), 3.8, 7.3], atol=1e-12)


def test_particle_observations_are_independent_and_include_thin_kicks() -> None:
    """Keep distinct states before and after the kick without changing the launch."""
    cor = Hcor(angle=.001)
    d = Drift(l=2.)
    line = MagneticLattice([cor, d])
    seed = Particle(E=1., s=3.)
    where = [d.centre, cor.entrance, cor.centre, cor.exit, d.exit]
    points = trace_obj(line, seed, observations=where)
    np.testing.assert_allclose([p.x for p in points], [.001, 0., 0., 0., .002])
    np.testing.assert_allclose([p.px for p in points], [.001, 0., .001, .001, .001])
    assert [p.s for p in points] == [4., 3., 3., 3., 5.]
    points[2].px = 8.
    assert points[3].px == trace_z(line, seed, cor.exit)[0].px == .001
    assert (seed.x, seed.px, seed.s) == (0., 0., 3.)


@pytest.mark.parametrize("reference", [None, "closed"])
def test_periodic_observations_use_the_full_ring(reference: Literal["closed"] | None) -> None:
    """Match the same one-turn solution for sparse and complete observations."""
    d = Drift(l=.7)
    qf = Quadrupole(l=.25, k1=1.8)
    qd = Quadrupole(l=.25, k1=-1.7)
    line = MagneticLattice([qf, d, qd, d])
    points = periodic_twiss(line, reference_orbit=reference,
                            observations=[d.exit(occurrence=1), qf.entrance, qd.centre, qd.exit])
    full = periodic_twiss(line, reference_orbit=reference)
    np.testing.assert_allclose([_values(points[i]) for i in (0, 1, 3)],
                               [_values(full[i]) for i in (-1, 0, 3)], atol=1e-12)
    assert points[2].s == pytest.approx(1.075)


def test_sliced_lattice_map_and_orbit_observations_retain_feeddown() -> None:
    """Check that the sextupole focuses a displaced orbit at its centre."""
    cor, d, sext = Hcor(angle=.001), Drift(l=1.), Sextupole(l=.2, k2=10.)
    line = MagneticLattice([cor, d, sext], method={"global": SecondTM})
    r = lattice_transfer_map(line, 1., start=cor.entrance, stop=sext.centre)
    assert r[1, 0] == pytest.approx(-.00105)
    assert line.R is r
    assert lattice_transfer_map(line, 1., start=cor.exit, stop=sext.centre)[1, 0] == 0.
    seed = Twiss(E=1., beta_x=2., beta_y=4.)
    orbit, = twiss(line, seed, observations=sext.centre, reference_orbit=Particle())
    design, = twiss(line, seed, observations=sext.centre)
    assert orbit.beta_x == pytest.approx(Twiss.track(r, seed).beta_x)
    assert design.beta_x == pytest.approx(2. + 1.1**2 / 2.)
    assert orbit.beta_x != pytest.approx(design.beta_x)


def test_ambiguous_faces_and_incompatible_sampling_options_raise_without_attachment() -> None:
    """Reject ambiguous or incompatible requests before assigning any exit state."""
    d = Drift(l=1.)
    q = Quadrupole(l=.25, k1=.5)
    lump = Matrix(l=.5)
    line = MagneticLattice([d, q, d, lump])
    seed = Twiss(E=1., beta_x=1., beta_y=1.)
    assert twiss(line, seed, observations=[]) == []
    with pytest.raises(ValueError, match="indices"):
        twiss(line, seed, observations=[q.exit, d.entrance])
    with pytest.raises(ValueError, match="Matrix"):
        twiss(line, seed, observations=lump.centre)
    with pytest.raises(ValueError, match="nPoints"):
        twiss(line, seed, nPoints=3, observations=q.exit)
    with pytest.raises(ValueError, match="attach2elem"):
        twiss(line, seed, attach2elem=[q], observations=q.exit)
    with pytest.raises(ValueError, match="observations"):
        twiss(line, seed, attach2elem=[q.centre])
    with pytest.raises(TypeError, match="distances"):
        trace_z(line, seed, [0., q.exit])
    assert not hasattr(q, "tws")
