import runpy

import numpy as np
import pytest

from ocelot.cpbd.beam import Twiss
from ocelot.cpbd.elements import Bend, Cavity, Drift, Matrix, Quadrupole
from ocelot.cpbd.latticeIO import LatticeIO
from ocelot.cpbd.magnetic_lattice import MagneticLattice


def _load_namespace(lines):
    namespace = {}
    exec("".join(lines), namespace)
    return namespace


@pytest.mark.parametrize("twiss_id", ["STSUB.385.B2", "Q'1 \"B2\" \\ µ\n", "123"])
def test_save_and_reload_twiss_id(tmp_path, twiss_id):
    """Entrance IDs are strings, even if they look like Python expressions."""
    lattice = MagneticLattice([Drift(l=1., eid="D1"), Quadrupole(l=0.2, eid="Q1")])
    entrance = Twiss(beta_x=4., beta_y=3., E=np.float64(2.4))
    entrance.id = twiss_id
    path = tmp_path / "lattice.py"
    lattice.save_as_py_file(path, twiss0=entrance)

    restored = runpy.run_path(str(path))["twiss0"]
    assert restored.id == twiss_id
    assert restored.E == entrance.E
    assert entrance.id == twiss_id


def test_save_and_reload_survey_rotations(tmp_path):
    from ocelot import SRot, YRot

    roll = SRot(-0.02, eid="ROLL")
    lattice = MagneticLattice([roll, YRot(0.003, eid="TURN"), SRot(eid="ZERO"), roll])
    path = tmp_path / "lattice.py"
    lattice.save_as_py_file(path)

    rebuilt = MagneticLattice(runpy.run_path(str(path))["cell"])
    assert [(type(e), e.id, e.angle) for e in rebuilt.sequence] == [
        (SRot, "ROLL", -0.02), (YRot, "TURN", 0.003), (SRot, "ZERO", 0.), (SRot, "ROLL", -0.02)
    ]
    assert rebuilt.sequence[0] is rebuilt.sequence[-1]


def test_save_keeps_existing_external_rotation_type(tmp_path, monkeypatch):
    # Lattices predating the native elements can define their own SRot.
    (tmp_path / "local_rotations.py").write_text(
        "from ocelot.cpbd.elements import SRot as NativeSRot\n"
        "class SRot(NativeSRot):\n"
        "    pass\n"
    )
    monkeypatch.syspath_prepend(str(tmp_path))
    from local_rotations import SRot

    path = tmp_path / "lattice.py"
    MagneticLattice([SRot(0.1, eid="ROLL"), Drift(l=2., eid="D")]).save_as_py_file(path)
    roll, _ = runpy.run_path(str(path))["cell"]
    assert type(roll) is SRot
    assert roll.angle == 0.1


def test_get_elements_returns_unique_sequence_elements_in_order():
    drift = Drift(l=0.2, eid="D.1")
    quad = Quadrupole(l=0.3, k1=1.4, eid="Q.1")
    lattice = MagneticLattice((drift, quad, drift))

    elements = LatticeIO._get_elements(lattice)

    assert elements == [drift, quad]
    assert drift.name == "d_1"
    assert quad.name == "q_1"


def test_lat2input_round_trips_bend_and_cavity_state():
    bend = Bend(l=1.2, angle=0.03, k1=-0.2, e1=0.01, e2=-0.02, eid="B1")
    cavity = Cavity(
        l=0.5,
        v=0.02,
        phi=30.0,
        freq=1.3e9,
        vx_up=-1.1e-5 + 2.2e-6j,
        vy_up=3.3e-5 - 4.4e-6j,
        vxx_up=5.5e-4 + 6.6e-5j,
        vxy_up=-7.7e-4 + 8.8e-5j,
        vx_down=9.9e-6 - 1.1e-6j,
        vy_down=-2.2e-5 + 3.3e-6j,
        vxx_down=4.4e-4 - 5.5e-5j,
        vxy_down=-6.6e-4 - 7.7e-5j,
        eid="C1",
    )
    lattice = MagneticLattice((bend, cavity))

    lines = LatticeIO.lat2input(lattice)
    text = "".join(lines)
    assert "from ocelot import *" not in text
    assert "from ocelot.cpbd.elements import Bend, Cavity" in text

    namespace = _load_namespace(lines)
    rebuilt = MagneticLattice(namespace["cell"], method=lattice.method)
    rebuilt_bend, rebuilt_cavity = rebuilt.sequence

    assert isinstance(rebuilt_bend, Bend)
    assert rebuilt_bend.id == bend.id
    assert rebuilt_bend.l == bend.l
    assert rebuilt_bend.angle == bend.angle
    assert rebuilt_bend.k1 == bend.k1
    assert rebuilt_bend.e1 == bend.e1
    assert rebuilt_bend.e2 == bend.e2

    assert isinstance(rebuilt_cavity, Cavity)
    assert rebuilt_cavity.id == cavity.id
    assert rebuilt_cavity.l == cavity.l
    assert rebuilt_cavity.v == cavity.v
    assert rebuilt_cavity.phi == cavity.phi
    assert rebuilt_cavity.freq == cavity.freq
    assert rebuilt_cavity.vx_up == cavity.vx_up
    assert rebuilt_cavity.vy_up == cavity.vy_up
    assert rebuilt_cavity.vxx_up == cavity.vxx_up
    assert rebuilt_cavity.vxy_up == cavity.vxy_up
    assert rebuilt_cavity.vx_down == cavity.vx_down
    assert rebuilt_cavity.vy_down == cavity.vy_down
    assert rebuilt_cavity.vxx_down == cavity.vxx_down
    assert rebuilt_cavity.vxy_down == cavity.vxy_down


def test_lat2input_round_trips_matrix_arrays():
    matrix = Matrix(l=0.4, delta_e=0.01, eid="M1")
    matrix.r[0, 0] = 1.1
    matrix.r[1, 5] = -0.02
    matrix.t[0, 0, 0] = 0.3
    matrix.t[4, 5, 5] = -0.4
    matrix.b[0, 0] = 0.05
    matrix.b[3, 0] = -0.07
    lattice = MagneticLattice((matrix,))

    namespace = _load_namespace(LatticeIO.lat2input(lattice))
    rebuilt_matrix = MagneticLattice(namespace["cell"], method=lattice.method).sequence[0]

    assert isinstance(rebuilt_matrix, Matrix)
    assert rebuilt_matrix.id == matrix.id
    assert rebuilt_matrix.l == matrix.l
    assert rebuilt_matrix.delta_e == matrix.delta_e
    np.testing.assert_allclose(rebuilt_matrix.r, matrix.r)
    np.testing.assert_allclose(rebuilt_matrix.t, matrix.t)
    np.testing.assert_allclose(rebuilt_matrix.b, matrix.b)
