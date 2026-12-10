"""Legacy import path for the Ocelot MAD-X adaptor."""

__author__ = 'Sergey Tomin'

from ocelot.adaptors.madx import (
    MadObj, RFcavity, c2py, collect_sequence, find_objects, lattice_str_from_madx,
    line_transform, madx2ocelot, madx_seq2ocelot_seq, parse_obj, replace_objects,
    save_lattice_str, subs_objects, translate,
)
from ocelot.cpbd.elements import (
    Bend, Cavity, Drift, Marker, Matrix, Monitor, Quadrupole, Sextupole,
    UnknownElement,
)


if __name__ == "__main__":
    lines = lattice_str_from_madx("petra3.txt")
    for line in lines:
        print(line)
    save_lattice_str(lines, "petra3.py")
