"""Position resolution and transport through complete and partial elements."""

from dataclasses import FrozenInstanceError
from typing import Literal, get_type_hints

import numpy as np
import pytest

from ocelot.common.globals import m_e_GeV
from ocelot.cpbd.elements import Cavity, Drift, Hcor, Matrix, Quadrupole, SBend, Sextupole
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.observation import Observation
from ocelot.cpbd.transformations import SecondTM, TransferMap


def test_observation_annotations_are_available_to_runtime_documentation() -> None:
    """Resolve the mutually referencing wrapper and observation annotations."""
    assert get_type_hints(Observation)["element"] == OpticElement | str | int
    boundary = OpticElement | Observation | None
    assert get_type_hints(MagneticLattice.__init__)["start"] == boundary
    assert get_type_hints(MagneticLattice.transfer_maps)["stop"] == boundary
    assert get_type_hints(MagneticLattice.first_order_transfer_matrix)["energy"] is float


def test_observation_selector_and_occurrence_are_lattice_relative() -> None:
    """Distinguish absolute indices, object occurrences and duplicate IDs."""
    import ocelot as ocl

    d = Drift(l=1., eid="D")
    other = Drift(l=2., eid="D")
    lat = MagneticLattice([d, other, d])
    assert ocl.Observation is Observation
    assert d.centre == Observation(d, "centre")
    assert d.centre(occurrence=1) == Observation(d, "centre", occurrence=1)
    assert lat.find_element_indices(d.centre) == [0, 2]
    assert lat.find_element_indices(Observation("D", "exit")) == [0, 1, 2]
    assert lat.resolve_observation(d.centre(occurrence=1)) == (2, "centre")
    assert lat.resolve_observation(Observation("D", "centre", occurrence=1)) == (1, "centre")
    assert lat.resolve_observation(Observation(np.int64(2), "entrance")) == (2, "entrance")
    assert lat.resolve_observation(other.exit) == (1, "exit")
    with pytest.raises(ValueError, match=r"indices \[0, 2\]"):
        lat.resolve_observation(d.exit)
    with pytest.raises(ValueError, match=r"indices \[0, 1, 2\]"):
        lat.resolve_observation(Observation("D", "exit"))
    assert MagneticLattice([other, d]).resolve_observation(d.exit) == (1, "exit")
    with pytest.raises(FrozenInstanceError):
        d.exit.face = "centre"
    with pytest.raises(AttributeError):
        d.exit = 3


@pytest.mark.parametrize("selector, face, occurrence, error", [
    (-1, "exit", None, ValueError), (0, "middle", None, ValueError),
    (True, "exit", None, TypeError), (1.0, "exit", None, TypeError),
    (2, "entrance", 0, ValueError), ("D", "centre", -1, ValueError),
    ("D", "exit", True, TypeError), ("D", "exit", 1.2, TypeError),
])
def test_invalid_observations(
    selector: int | float | str, face: str, occurrence: int | float | None, error: type[Exception],
) -> None:
    """Check runtime validation even for inputs excluded by the type hints."""
    with pytest.raises(error):
        Observation(selector, face, occurrence=occurrence)  # ty: ignore[invalid-argument-type]


def test_invalid_and_reversed_ranges_and_unknown_matrix_interior() -> None:
    """Apply identical resolution rules to design and polynomial transport."""
    d, m = Drift(l=1.), Matrix(l=1., eid="M")
    lat = MagneticLattice([d, m])
    for calculate in (lat.transfer_maps, lat.first_order_transfer_matrix):
        for start in [Observation(2, "exit"), Observation("absent", "exit"),
                      d.exit(occurrence=1), Drift(eid=d.id).entrance]:
            with pytest.raises(ValueError):
                calculate(1., start=start)
        with pytest.raises(ValueError, match="before"):
            calculate(1., start=d.exit, stop=d.centre)
        with pytest.raises(ValueError, match="before"):
            calculate(1., start=m.entrance, stop=d.exit)
        with pytest.raises(ValueError, match="Matrix"):
            calculate(1., stop=m.centre)


def test_ordered_thin_maps_and_identity_intervals() -> None:
    """Preserve both thin lenses at one s and exclude both from the gap between them."""
    d1, d2 = Drift(l=2.), Drift(l=2.)
    q = Matrix(eid="Q")
    q.r[:] = np.eye(6)
    q.r[1, 0], q.r[3, 2] = -.5, .5
    lat = MagneticLattice([d1, q, q, d2])
    a, b = q.entrance(occurrence=0), q.exit(occurrence=0)
    c, e = q.entrance(occurrence=1), q.exit(occurrence=1)
    for start, stop, expected in [(a, b, q.r), (b, c, np.eye(6)), (a, e, q.r @ q.r),
                                  (a, q.centre(occurrence=0), q.r), (b, b, np.eye(6)),
                                  (d1.centre, d1.centre, np.eye(6))]:
        np.testing.assert_array_equal(lat.first_order_transfer_matrix(1., start, stop), expected)
        offset, r, tensor = lat.transfer_maps(1., start=start, stop=stop)
        np.testing.assert_array_equal(r, expected)
        assert not offset.any() and not tensor.any()
    r = lat.first_order_transfer_matrix(1., start=d1.centre, stop=d2.centre)
    np.testing.assert_allclose(r[:2, :2], [[0, 1], [-1, 0]], atol=1e-14)
    np.testing.assert_allclose(r[2:4, 2:4], [[2, 3], [1, 2]], atol=1e-14)
    assert lat.transfer_maps(1., True, d1.centre, d2.centre)[-1] == [1., 1., 1., 2.]
    assert lat.transfer_maps(1., True, b, c) == ([], [], [], [])


def test_whole_element_selection_and_printed_partial_lengths() -> None:
    """Make sequence selection, construction and printed distances agree."""
    a, d, b = Drift(l=4., eid="A"), Drift(l=1., eid="D"), Drift(l=2., eid="B")
    cell = [a, d, b]
    lat = MagneticLattice(cell)
    assert lat.get_sequence_part(a.exit, b.entrance) == [d]
    assert lat.get_sequence_part(a, b.entrance) == [a, d]
    assert MagneticLattice(cell, start=a.exit, stop=b).sequence == [d, b]
    assert lat.get_sequence_part(a.exit, d.entrance) == []
    partial = lat.get_sequence_part(a.centre, b.centre)
    assert partial[1] is d
    assert [elem.l for elem in partial] == [2., 1., 1.]
    assert [elem.l for elem in cell] == [4., 1., 2.]
    rows = lat.print_sequence(a.centre, b.centre)[1:]
    assert [row.split()[0] for row in rows] == ["A", "D", "B"]
    assert [float(row.split()[-1]) for row in rows] == [2., 3., 4.]


def test_standalone_centre_cuts_retain_fields_and_do_not_mutate_the_source() -> None:
    """Scale integrated kicks while retaining the original quadrupole gradient."""
    q, cor = Quadrupole(l=.4, k1=.8), Hcor(l=.8, angle=.002)
    lat = MagneticLattice([q, cor])
    section = MagneticLattice(lat.sequence, start=q.centre, stop=cor.centre)
    assert section.sequence[0].k1 == q.k1
    assert section.sequence[1].angle == cor.angle / 2
    assert (q.l, cor.l, cor.angle) == (.4, .8, .002)
    for actual, expected in zip(section.transfer_maps(1.), lat.transfer_maps(1., start=q.centre, stop=cor.centre)):
        np.testing.assert_allclose(actual, expected, atol=1e-14)
    bend = SBend(l=1., angle=.1)
    with pytest.raises(ValueError, match="standalone"):
        MagneticLattice([bend], start=bend.centre)


def test_upstream_acceleration_and_segment_energy_conventions() -> None:
    """Both APIs accept energy in GeV, with different reference points after RF.

    The first-order matrix advances the entrance energy to the drift.
    The polynomial map takes the energy already reached at the drift.
    Check both against the analytical R56 for the remaining two metres.
    """
    cavity = Cavity(l=.4, v=.05, phi=26., freq=1.3e9)
    d = Drift(l=4.)
    lat = MagneticLattice([cavity, d])
    e0 = .12
    local = e0 + cavity.v * np.cos(np.deg2rad(cavity.phi))
    expected = np.eye(6)
    expected[0, 1] = expected[2, 3] = 2.
    expected[4, 5] = -2. / ((local / m_e_GeV)**2 - 1.)
    design = lat.first_order_transfer_matrix(energy=e0, start=d.centre, stop=d.exit)
    _, linear, _ = lat.transfer_maps(energy=local, start=d.centre, stop=d.exit)
    np.testing.assert_allclose(design, expected, rtol=1e-13)
    np.testing.assert_allclose(linear, expected, rtol=1e-13)
    assert lat.transfer_maps(energy=e0, start=d.centre)[1][4, 5] != pytest.approx(design[4, 5])


def test_short_drift_has_two_distinct_halves() -> None:
    """Keep centres distinct even for drifts shorter than the edge tolerance."""
    d = Drift(l=1e-12)
    lat = MagneticLattice([d], method={"global": SecondTM})
    for start, stop in [(d.entrance, d.centre), (d.centre, d.exit)]:
        assert lat.transfer_maps(1., start=start, stop=stop)[1][0, 1] == d.l / 2
        assert lat.first_order_transfer_matrix(1., start=start, stop=stop)[0, 1] == d.l / 2


def test_long_quadrupole_uses_its_native_half_map() -> None:
    """Avoid a poorly conditioned solve in the defocusing plane."""
    q = Quadrupole(l=30., k1=1.)
    lat = MagneticLattice([q])
    right = lat.first_order_transfer_matrix(1., start=q.centre)
    np.testing.assert_allclose(right, lat.first_order_transfer_matrix(1., stop=q.centre), rtol=1e-14)


@pytest.mark.parametrize("method", [TransferMap, SecondTM])
@pytest.mark.parametrize("kind", ["bend", "rf", "quadrupole"])
def test_split_maps_keep_edges_rf_phase_and_rotation(
    method: type[TransferMap] | type[SecondTM], kind: Literal["bend", "rf", "quadrupole"],
) -> None:
    """Compose the two halves at the correct local energy with each edge applied once."""
    if kind == "bend":
        element = SBend(l=1., angle=.24, e1=.11, e2=-.04, tilt=.12)
    elif kind == "rf":
        element = Cavity(l=.7, v=.04, freq=1.3e9, phi=-38., vxx_up=.005, vxx_down=-.002)
    else:
        element = Quadrupole(l=.5, k1=1., tilt=.4)
    lat = MagneticLattice([element], method={"global": method})
    e0 = .13
    mid_energy = e0 + sum(tm.get_delta_e() for tm in element.first_order_tms) / 2
    maps = tuple(element.tms)
    full = lat.first_order_transfer_matrix(e0)
    left = lat.first_order_transfer_matrix(e0, stop=element.centre)
    right = lat.first_order_transfer_matrix(e0, start=element.centre)
    np.testing.assert_allclose(right @ left, full, atol=1e-13)
    _, rs, _, s = lat.transfer_maps(e0, True, stop=element.centre)
    assert s == ([0.] if element.has_edge else []) + [element.l / 2]
    np.testing.assert_allclose(rs[-1], left, atol=1e-13)
    _, rs, _, s = lat.transfer_maps(mid_energy, True, start=element.centre)
    assert s == [element.l / 2] * (2 if element.has_edge else 1)
    np.testing.assert_allclose(rs[-1], right, atol=1e-13)
    assert tuple(element.tms) == maps


def test_design_matrix_follows_first_order_perturbations_without_steering_feeddown() -> None:
    """Subtract the steered reference and compare all six input directions."""
    cor = Hcor(angle=.001)
    sext = Sextupole(l=.2, k2=10.)
    quad = Quadrupole(l=.3, k1=1.5, tilt=.2)
    lat = MagneticLattice([cor, Drift(l=1.), sext, quad], method={"global": SecondTM})
    assert lat.first_order_transfer_matrix(1., stop=sext.exit)[1, 0] == 0.
    assert lat.transfer_maps(1., stop=sext.exit)[1][1, 0] == pytest.approx(-.0022)
    perturbations = np.column_stack((np.zeros(6), np.eye(6) * 1e-5))
    for elem in lat.sequence:
        for tm in elem.first_order_tms:
            tm.map_function(perturbations, 1.)
    observed = (perturbations[:, 1:] - perturbations[:, :1]) / 1e-5
    np.testing.assert_allclose(lat.first_order_transfer_matrix(1., cor.entrance, quad.exit), observed, atol=1e-13)
