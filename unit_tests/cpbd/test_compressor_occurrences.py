"""Compressor geometry needs four distinct, unambiguous dipole placements."""

from pathlib import Path
from typing import cast

import numpy as np
import pytest

from ocelot.cpbd.elements import Bend, Drift, RBend, SBend
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.utils.acc_utils import BunchCompressorUpdate
from ocelot.utils.section_track import SectionTrack


def _analyse(
    lattice: MagneticLattice, dipoles: list[Bend | RBend | SBend], section: bool, tmp_path: Path
) -> BunchCompressorUpdate | SectionTrack:
    """Run one of the two public compressor entry points with the same inputs."""
    if section:
        line = SectionTrack(data_dir=tmp_path)
        line.lattice = lattice
        line.dipoles = dipoles
        line.bc_analysis()
        return line
    return BunchCompressorUpdate(lattice, dipoles)


@pytest.mark.parametrize("section", [False, True])
@pytest.mark.parametrize(("problem", "message"), [
    ("reused", r"indices \[0, 8\]"),
    ("absent", "not present"),
    ("duplicate", "distinct"),
    ("observation", "dipole objects"),
    ("drift", "dipole objects"),
    ("too_few", "exactly 4"),
])
def test_invalid_compressor_is_rejected_before_mutation(
    problem: str, message: str, section: bool, tmp_path: Path
) -> None:
    """Reject invalid dipoles before sorting, assigning positions or copying shoulders."""
    a, b, c, e = [Bend(l=.1, eid="B") for _ in range(4)]
    drift = Drift(l=1., eid="D")
    cell = [a, drift, b, drift, c, drift, e]
    requested: list[Bend | RBend | SBend] = [e, b, c, a]
    if problem == "reused":
        cell.extend([drift, a])
    elif problem == "absent":
        requested[-1] = Bend(l=.1, eid="B")
        requested[-1].s_pos = 0.  # Stale position from a different lattice.
    elif problem == "duplicate":
        requested[-1] = c
    elif problem == "observation":
        # Simulate untyped input targeting a single placement of a shared magnet.
        cell.extend([drift, e])
        requested[0] = cast(Bend, e.exit(occurrence=0))
    elif problem == "drift":
        cell[-1] = Drift(l=1., eid="D")
        requested[0] = cast(Bend, cell[-1])
    else:
        requested.pop()
    lattice = MagneticLattice(cell)
    original = requested.copy()
    with pytest.raises(ValueError, match=message):
        _analyse(lattice, requested, section, tmp_path)
    assert requested == original
    assert all(before is after for before, after in zip(cell, lattice.sequence, strict=True))
    assert all(not hasattr(magnet, "s_pos") for magnet in (a, b, c, e))


@pytest.mark.parametrize("section", [False, True])
def test_same_id_dipoles_and_shared_drifts_remain_valid(section: bool, tmp_path: Path) -> None:
    """Use sequence order for equal IDs and isolate every adjustable drift placement."""
    a, b, c, e = [kind(l=.1, eid="B") for kind in (RBend, Bend, SBend, Bend)]
    drift = Drift(l=1., eid="D")
    lattice = MagneticLattice([a, drift, drift, b, drift, c, drift, e])
    geometry = _analyse(lattice, [c, e, a, b], section, tmp_path)
    assert geometry.dipoles is not None
    assert list(geometry.dipoles) == [a, b, c, e]
    np.testing.assert_allclose([magnet.s_pos for magnet in (a, b, c, e)], [0., 2.1, 3.2, 4.3])
    assert geometry.left_shoulder == lattice.sequence[1:3]
    assert geometry.right_shoulder == lattice.sequence[6:7]
    assert lattice.sequence[4] is drift
    assert len({id(lattice.sequence[i]) for i in [1, 2, 4, 6]}) == 4
    for element in lattice.sequence:
        assert lattice[element] is element

    if isinstance(geometry, SectionTrack):
        geometry.change_bc_shoulders(4.)
    else:
        geometry.update(rho=0., bc_gap=4.)
    np.testing.assert_allclose([lattice.sequence[i].l for i in [1, 2, 4, 6]], [2., 2., 1., 4.])
