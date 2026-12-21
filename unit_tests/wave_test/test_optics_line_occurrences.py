"""Photon beamline boundaries refer to unique optics element objects."""

from typing import Literal

import pytest

from ocelot.rad.optics_elements import FreeSpace, ThinLens
from ocelot.rad.optics_line import OpticsLine


@pytest.mark.parametrize("boundary", ["start", "stop"])
def test_ambiguous_or_missing_boundary_fails_before_mask_creation(
    boundary: Literal["start", "stop"],
) -> None:
    """Reject a repeated object and a different object carrying the same ID."""
    drift = FreeSpace(l=1., eid="D")
    cell = [drift, ThinLens(), drift]
    with pytest.raises(ValueError, match=rf"{boundary}.*indices \[0, 2\]"):
        OpticsLine(cell, **{boundary: drift})
    with pytest.raises(ValueError, match=rf"{boundary}.*not present"):
        OpticsLine(cell, **{boundary: FreeSpace(l=1., eid="D")})
    assert not hasattr(drift, "mask")


def test_unique_boundaries_preserve_shared_interior_elements_and_same_ids() -> None:
    """Keep ordered propagation, nested sequences and inclusive endpoints."""
    first, last = ThinLens(eid="L"), ThinLens(eid="L")
    drift = FreeSpace(l=1.)
    line = OpticsLine([first, (drift, drift), last], start=first, stop=last)
    assert line.sequence == [first, drift, drift, last]
    assert line.get_sequence_part(last, last) == [last]
    assert line.get_sequence_part(None, first) == [first]
    assert line.get_sequence_part(last, None) == [last]
