import pytest

from ocelot.adaptors import read_lattice_elegant
from ocelot.cpbd.elements import Quadrupole


def write_quadrupole_tables(tmp_path, s="+1.5E+00", z="1", k1="-2.5e-1"):
    survey = tmp_path / "quad.flo"
    parameters = tmp_path / "quad.par"
    survey.write_text(
        "\n" * 5 + "ElementName\tElementType\ts\tZ\n\n\n"
        + f"Q1\tQUAD\t{s}\t{z}\n"
    )
    parameters.write_text(
        "\n" * 6 + "Q1\tL\t0.2\tQUAD\n"
        + f"Q1\tK1\t{k1}\tQUAD\nQ1\tTILT\t0\tQUAD\n"
    )
    return survey, parameters


def test_read_elegant_numeric_tables(tmp_path):
    quad, = read_lattice_elegant(*write_quadrupole_tables(tmp_path))

    assert isinstance(quad, Quadrupole)
    assert quad.id == "Q1"
    assert (quad.s, quad.z, quad.l, quad.k1, quad.tilt) == (1.5, 1, 0.2, -0.25, 0)


@pytest.mark.parametrize("column", ["s", "z", "k1"])
def test_read_elegant_rejects_expressions_in_numeric_cells(tmp_path, column):
    tables = write_quadrupole_tables(tmp_path, **{column: "1 + 2"})

    with pytest.raises(ValueError):
        read_lattice_elegant(*tables)
