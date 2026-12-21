"""Device selection and dipole conversion in lattices with reused elements."""

import math
from unittest.mock import patch

import pytest

from ocelot.cpbd.elements import Bend, Drift, Hcor, Monitor, Vcor
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.orbit_correction import Orbit
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.utils.bump_utils import convert_cors2dipoles


@pytest.mark.parametrize("device", [Monitor, Hcor, Vcor])
def test_orbit_validates_all_devices_before_writing_positions(
    device: type[Monitor | Hcor | Vcor],
) -> None:
    """A later ambiguous device must not reset earlier BPM readings or positions."""
    bpm, h = Monitor(eid="B"), Hcor(eid="H")
    bpm.x_ref = .003
    shared = device(eid="shared")
    lattice = MagneticLattice([bpm, h, shared, Drift(l=1., eid="D"), shared])
    with pytest.raises(ValueError, match=r"shared.*indices \[2, 4\]"):
        Orbit(lattice)
    assert bpm.x_ref == .003
    for element in (bpm, h, shared):
        assert not hasattr(element, "lat_inx")
        assert not hasattr(element, "s")


def test_bpm_filter_ignores_unselected_repeats_and_preserves_previous_selection() -> None:
    """Only matching BPM IDs require unique placements, even when refreshing the list."""
    shared, bpm = Monitor(eid="other"), Monitor(l=.2, eid="B")
    bpm.weight = .25
    d = Drift(l=1., eid="D")
    orbit = Orbit(MagneticLattice([shared, d, bpm, d, shared]), empty=True)
    assert orbit.create_bpms(["B"]) == [bpm]
    assert (bpm.lat_inx, bpm.s, bpm.weight) == (2, 1.1, .25)
    bpm.x_ref = .001
    with pytest.raises(ValueError, match="other.*appears 2 times"):
        orbit.create_bpms(bpm_list=["other", "B"])
    assert orbit.bpms == [bpm]
    assert bpm.x_ref == .001
    assert not hasattr(shared, "lat_inx")


def test_corrector_filter_preserves_both_planes_when_selection_fails() -> None:
    """An ambiguous vertical corrector must not replace the horizontal selection."""
    shared = Vcor(eid="other")
    h, v = Hcor(l=.2, eid="H"), Vcor(l=.4, eid="V")
    d = Drift(l=1., eid="D")
    orbit = Orbit(MagneticLattice([d, shared, v, d, h, shared]), empty=True)
    orbit.create_correctors(["H", "V"])
    assert (v.lat_inx, h.lat_inx) == (2, 4)
    assert (v.s, h.s) == pytest.approx((1.2, 2.5))
    with pytest.raises(ValueError, match="other.*appears 2 times"):
        orbit.create_correctors(cor_list=["other"])
    assert orbit.hcors == [h]
    assert orbit.vcors == [v]
    assert not hasattr(shared, "s")


def test_orbit_accepts_distinct_instances_with_equal_ids() -> None:
    """An ID filter can select more than one device in lattice order."""
    b1, b2 = Monitor(eid="B"), Monitor(eid="B")
    h1, h2 = Hcor(eid="H"), Hcor(eid="H")
    orbit = Orbit(MagneticLattice([h1, b1, h2, b2]), empty=True)
    assert orbit.create_bpms(["B"]) == [b1, b2]
    orbit.create_correctors(["H"])
    assert orbit.hcors == [h1, h2]
    assert [device.lat_inx for device in (h1, b1, h2, b2)] == [0, 1, 2, 3]


@pytest.mark.parametrize("missing", [False, True])
def test_conversion_resolves_each_corrector_before_tracking(missing: bool) -> None:
    """Reject missing and multiply placed objects regardless of matching IDs."""
    first, shared = Hcor(eid="C"), Vcor(eid="V")
    lat = MagneticLattice([first, shared, Drift(l=1., eid="D"), shared])
    selected = Vcor(eid="V") if missing else shared
    message = "not present" if missing else r"indices \[1, 3\]"
    with patch("ocelot.utils.bump_utils.lattice_track") as track:
        with pytest.raises(ValueError, match=message):
            convert_cors2dipoles(lat, [first, selected])
        track.assert_not_called()
    assert not hasattr(first, "s0")


def test_conversion_requires_corrector_objects_before_tracking() -> None:
    """A face identifies a position, but conversion replaces a whole corrector."""
    h = Hcor(eid="H")
    lat = MagneticLattice([h, h])
    with patch("ocelot.utils.bump_utils.lattice_track") as track:
        with pytest.raises(TypeError, match="Hcor or Vcor"):
            convert_cors2dipoles(lat, [h.exit(occurrence=1)])  # type: ignore[list-item]
        track.assert_not_called()


def test_conversion_uses_placement_edges_for_distinct_same_id_correctors() -> None:
    """Co-located kicks have separate entrance and exit momenta in tracking order."""
    h = Hcor(l=.2, angle=.001, eid="C")
    v = Vcor(l=.1, angle=-.002, eid="C")
    shared = Hcor(angle=.003, eid="C")
    d = Drift(l=1., eid="D")
    lat = MagneticLattice([d, shared, h, v, shared, d], method={Drift: SecondTM})
    result = convert_cors2dipoles(lat, [v, h], 1.)
    left, first, horizontal, vertical, last, right = result.sequence
    assert left is right is d
    assert isinstance(d.tms[0], SecondTM)
    assert first is last is shared
    assert isinstance(horizontal, Bend) and isinstance(vertical, Bend)
    assert horizontal.id == vertical.id == "C"
    assert (horizontal.e1, horizontal.e2, horizontal.tilt) == pytest.approx((.003, .004, 0.))
    assert (vertical.e1, vertical.e2, vertical.tilt) == pytest.approx((0., -.002, math.pi / 2))
    assert lat.sequence[2] is h and lat.sequence[3] is v
    assert not hasattr(shared, "s0") and not hasattr(d, "s1")
