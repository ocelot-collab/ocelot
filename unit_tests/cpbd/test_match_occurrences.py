"""Occurrence selection in the dictionary matchers' two-point constraints."""

import numpy as np
import pytest

from ocelot.cpbd.beam import ParticleArray, Twiss
from ocelot.cpbd.elements import Drift, Marker
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.match import match, match_beam
from ocelot.cpbd.navi import Navigator
from ocelot.cpbd.observation import Observation


def _bunch() -> ParticleArray:
    """Make a symmetric test bunch with a 1 m beta function in each plane."""
    bunch = ParticleArray(12)
    bunch.E = 1.
    bunch.q_array[:] = 1e-12
    bunch.rparticles[:] = 1e-5 * np.c_[np.eye(6), -np.eye(6)]
    return bunch


def _fit_offset(first: Drift, second: Drift, reference: Drift | Observation, beam: bool) -> float:
    """Fit the final drift so the marker lies 3 m after the reference sample."""
    knob = Drift(l=1., eid="GAP")
    end = Marker(eid="END")
    lat = MagneticLattice([first, second, knob, end])
    targets = {end: {"s": ["->", reference, 3.]}}
    if beam:
        fitted = match_beam(lat, targets, [knob], _bunch(), Navigator(lat), verbose=False)
    else:
        seed = Twiss(E=1., beta_x=1., beta_y=1.)
        fitted = match(lat, targets, [knob], seed, verbose=False)
    return float(fitted[0])


@pytest.mark.parametrize("beam", [False, True])
def test_arrow_rejects_repeated_reference(beam: bool) -> None:
    """The last upstream sample must not silently replace the first."""
    shared = Drift(l=1., eid="D")
    with pytest.raises(ValueError, match=r"indices \[0, 1\]"):
        _fit_offset(shared, shared, shared, beam)


@pytest.mark.parametrize("beam", [False, True])
def test_arrow_resolves_plain_reference_by_identity(beam: bool) -> None:
    """Same-ID drifts have distinct samples, and a third object is absent."""
    first, second = Drift(l=1., eid="D"), Drift(l=1., eid="D")
    # Design optics sample the first exit, beam matching the first entrance.
    expected = 1. if beam else 2.
    assert _fit_offset(first, second, first, beam) == pytest.approx(expected, abs=1e-3)
    with pytest.raises(ValueError, match="not present"):
        _fit_offset(first, second, Drift(l=1., eid="D"), beam)
    with pytest.raises(ValueError, match=r"indices \[0, 1\]"):
        _fit_offset(first, second, Observation("D", "exit"), beam)


@pytest.mark.parametrize("beam", [False, True])
def test_arrow_selects_one_reference_face(beam: bool) -> None:
    """The distance from the first centre to the marker is 1.5 m plus the knob."""
    shared = Drift(l=1., eid="D")
    reference = shared.centre(occurrence=0)
    assert _fit_offset(shared, shared, reference, beam) == pytest.approx(1.5, abs=1e-3)


@pytest.mark.parametrize("shared_first", [False, True])
def test_delta_requires_two_unambiguous_endpoints(shared_first: bool) -> None:
    """Check both endpoints even when their order differs from lattice order."""
    shared = Drift(l=1., eid="D")
    other = Drift(l=1., eid="D")
    lat = MagneticLattice([shared, other, shared])
    start, stop = (shared, other) if shared_first else (other, shared)
    delta = {start: ["s", 0.], stop: ["s", 0.], "val": 2., "weight": 1.}
    seed = Twiss(E=1., beta_x=1., beta_y=1.)
    with pytest.raises(ValueError, match=r"indices \[0, 2\]"):
        match(lat, {"delta": delta}, [shared], seed, verbose=False)


def test_delta_distinguishes_two_placements_of_one_drift() -> None:
    """The distance between successive exits equals the shared drift length."""
    shared = Drift(l=1., eid="D")
    lat = MagneticLattice([shared, shared])
    delta = {shared.exit(occurrence=0): ["s", 0.], shared.exit(occurrence=1): ["s", 0.],
             "val": 2., "weight": 1.}
    seed = Twiss(E=1., beta_x=1., beta_y=1.)
    fitted = match(lat, {"delta": delta}, [shared], seed, verbose=False)
    assert fitted[0] == pytest.approx(2., abs=1e-5)


def test_delta_requires_two_distinct_dictionary_keys() -> None:
    """Using the same key twice leaves only one endpoint in a Python dictionary."""
    drift = Drift(l=1., eid="D")
    lat = MagneticLattice([drift])
    delta = {drift: ["s", 0.], "val": 2., "weight": 1.}
    seed = Twiss(E=1., beta_x=1., beta_y=1.)
    with pytest.raises(ValueError, match="exactly two"):
        match(lat, {"delta": delta}, [drift], seed, verbose=False)


def test_beam_direct_target_still_applies_at_every_placement() -> None:
    """The fit minimizes (L - 3)^2 + (2L - 3)^2 at both markers."""
    knob, target = Drift(l=1., eid="D"), Marker(eid="END")
    lat = MagneticLattice([knob, target, knob, target])
    fitted = match_beam(lat, {target: {"s": 3.}}, [knob], _bunch(), Navigator(lat), verbose=False)
    assert fitted[0] == pytest.approx(1.8, abs=1e-3)
