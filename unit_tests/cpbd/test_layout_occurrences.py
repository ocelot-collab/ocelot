"""Verify that each layout branch starts at one well-defined parent position."""

import numpy as np
import pytest

from ocelot.cpbd.elements import Drift, SBend
from ocelot.cpbd.layout import MachineLayout
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.observation import Face, Observation


def _layout(parent: MagneticLattice, anchor: str | int | Observation) -> MachineLayout:
    """Register the child first so anchor resolution has to wait for the survey."""
    layout = MachineLayout()
    child = MagneticLattice([Drift(l=1., eid="D")])
    layout.add_line("child", child, parent_name="parent", anchor_element_id=anchor)
    layout.add_line("parent", parent)
    return layout


def test_plain_anchor_requires_one_id_and_defaults_to_exit() -> None:
    """Reject duplicate IDs even on different objects and retain unique ID behavior."""
    a = Drift(l=1., eid="D")
    b = Drift(l=2., eid="D")
    parent = MagneticLattice([a, b, Drift(l=3., eid="END")])
    assert _layout(parent, "END").survey()["child"][0]["Z"] == 6.
    with pytest.raises(ValueError, match=r"D.*indices \[0, 1\]"):
        _layout(parent, "D").survey()
    with pytest.raises(ValueError, match="missing"):
        _layout(parent, "missing").survey()
    assert _layout(parent, b.entrance).survey()["child"][0]["Z"] == 1.
    assert _layout(parent, Observation("D", "exit", occurrence=1)).survey()["child"][0]["Z"] == 3.


def test_numeric_anchor_id_is_distinct_from_an_observation_index() -> None:
    """Keep numeric IDs working even when their value is also a valid index."""
    parent = MagneticLattice([Drift(l=1., eid=1), Drift(l=2., eid="1")])
    assert _layout(parent, 1).survey()["child"][0]["Z"] == 1.
    assert _layout(parent, Observation(1, "exit")).survey()["child"][0]["Z"] == 3.


@pytest.mark.parametrize("face", ["entrance", "centre", "exit"])
def test_branch_inherits_position_and_orientation_of_selected_bend(face: Face) -> None:
    """Follow the local tangent at the correct face of a repeated tilted bend."""
    bend = SBend(l=1., angle=0.1, tilt=0.3, eid="B")
    parent = MagneticLattice([bend, Drift(l=2., eid="D"), bend])
    midpoints, exits = parent.survey()
    point = {"entrance": exits[2], "centre": midpoints[3], "exit": exits[3]}[face]
    with pytest.raises(ValueError, match="indices"):
        _layout(parent, bend.exit).survey()
    branch = _layout(parent, Observation(bend, face, occurrence=1)).survey()["child"]
    np.testing.assert_allclose(branch[0]["r_end"], point["r_end"])
    np.testing.assert_allclose(branch[0]["W"], point["W"], atol=1e-14)
    np.testing.assert_allclose(branch[-1]["r_end"], point["r_end"] + point["W"][:, 2])


def test_child_can_branch_from_a_parent_that_is_itself_a_branch() -> None:
    """Use global survey coordinates at a centre and the next line's entrance."""
    layout = _layout(MagneticLattice([Drift(l=2., eid="D")]), Observation(0, "centre"))
    layout.add_line("branch", MagneticLattice([Drift(l=3., eid="D")]), "child", Observation(0, "entrance"))
    assert layout.survey()["branch"][-1]["Z"] == 4.
