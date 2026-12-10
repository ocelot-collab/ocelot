import pytest

from ocelot.adaptors import madx, madx_old
from ocelot.cpbd.elements import Cavity, Drift, Marker, Matrix, Quadrupole


@pytest.fixture(params=[madx.madx2ocelot, madx_old.madx2ocelot], ids=["madx", "madx_old"])
def convert(request):
    return request.param


@pytest.fixture
def arc_file(tmp_path):
    path = tmp_path / "arc.seq"
    path.write_text(
        """\
KQ = 2.5e-1;
offset = KQ;
strength := 2 * KQ;
base: quadrupole, l=0.4;
QF: base, k1:=strength;
KQ = 0.5; ! offset keeps its original value, strength follows KQ
ARC: sequence, l=4, refer=centre;
    QF, at=1 + offset;
    BPM: marker, at=2.5;
endsequence;
"""
    )
    return path


def test_sequence_geometry(convert, arc_file):
    cell = convert(arc_file, exclude_elems=[])

    assert [type(element) for element in cell] == [Drift, Quadrupole, Drift, Marker, Drift]
    assert [element.l for element in cell] == pytest.approx([1.05, 0.4, 1.05, 0.0, 1.5])
    assert cell[1].id == "qf"
    assert cell[1].k1 == pytest.approx(1.0)
    assert cell[3].id == "bpm"


def test_exclude_last_element_preserves_sequence_length(convert, arc_file):
    cell = convert(arc_file, exclude_elems=["BPM"])

    assert [type(element) for element in cell] == [Drift, Quadrupole, Drift]
    assert [element.l for element in cell] == pytest.approx([1.05, 0.4, 2.55])


def test_default_attribute_values_and_return(tmp_path):
    path = tmp_path / "defaults.seq"
    path.write_text(
        "q: quadrupole; m: matrix; k = 0.5;\n"
        "arc: sequence, l:=m->rm11 + k;\n"
        "bpm: marker, at=q->l; endsequence; return; k = 9;\n"
    )

    start, bpm, end = madx.madx2ocelot(path, exclude_elems=[])

    assert bpm.id == "bpm"
    assert (start.l, end.l) == (0.0, 1.5)


@pytest.mark.parametrize(("refer", "first_drift", "last_drift"), [
    ("entry", 1.0, 0.5),
    ("exit", 0.5, 1.0),
])
def test_repeated_element_and_placement_reference(tmp_path, refer, first_drift, last_drift):
    path = tmp_path / "repeated.seq"
    path.write_text(
        "cell.l = 4; q.1: quadrupole, l=0.5;\n"
        f"arc: sequence, l=cell.l, refer={refer};\n"
        "    q.1, at=1;\n"
        "    q.1, at=1 + 4 * q.1->l;\n"
        "endsequence;\n"
    )

    cell = madx.madx2ocelot(path, exclude_elems=[])

    assert cell[1] is cell[3]
    assert cell[1].id == "q.1"
    assert [element.l for element in cell] == pytest.approx([first_drift, 0.5, 1.5, 0.5, last_drift])


def test_rf_units_and_matrix_coordinates(tmp_path):
    path = tmp_path / "rf.seq"
    path.write_text(
        "line1: sequence, l=3;\n"
        "    acc: rfcavity, volt=25, freq=1300, lag=1/12, at=1;\n"
        "    m: matrix, rm12=0.25, rm56=0.5, kick5=0.01, at=2;\n"
        "endsequence;\n"
    )

    _, rf, _, matrix, _ = madx.madx2ocelot(path, exclude_elems=[])

    assert isinstance(rf, Cavity)
    assert rf.v == pytest.approx(0.025)
    assert rf.freq == pytest.approx(1.3e9)
    assert rf.phi == pytest.approx(60)
    assert isinstance(matrix, Matrix)
    assert list(matrix.r.diagonal()) == [1.0] * 6
    assert matrix.r[0, 1] == pytest.approx(0.25)
    assert matrix.r[4, 5] == pytest.approx(-0.5)
    assert matrix.b[4, 0] == pytest.approx(-0.01)


def test_power_associativity(tmp_path):
    path = tmp_path / "powers.seq"
    path.write_text(
        "arc: sequence, l=2^(3^2);\n"
        "    location: marker, at=2^3^2;\n"
        "endsequence;\n"
    )

    first, _, last = madx.madx2ocelot(path, exclude_elems=[])

    assert first.l == pytest.approx(64)
    assert first.l + last.l == pytest.approx(512)


@pytest.mark.parametrize("expression", ["[0.1, 0.2][0]", "float('0.2')"])
def test_rejects_python_only_expressions(convert, tmp_path, expression):
    path = tmp_path / "invalid.seq"
    path.write_text(
        f"kq = {expression};\n"
        "qf: quadrupole, l=0.2, k1=kq;\n"
        "arc: sequence, l=2;\n"
        "    qf, at=1;\n"
        "endsequence;\n"
    )

    with pytest.raises(ValueError):
        convert(path, exclude_elems=[])


@pytest.mark.parametrize("body", [
    "qf: unknown_element, l=0.2, at=1; endsequence;",
    "qf: quadrupole, unknown_parameter=0.2, at=1; endsequence;",
    "qf: quadrupole, l=0.2, at=1;",
])
def test_rejects_invalid_sequence(tmp_path, body):
    path = tmp_path / "invalid.seq"
    path.write_text(f"arc: sequence, l=2;\n{body}\n")

    with pytest.raises(ValueError, match=r"invalid\.seq"):
        madx.madx2ocelot(path, exclude_elems=[])
