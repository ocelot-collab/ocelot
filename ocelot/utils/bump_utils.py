"""
Utils for creating closed bumps in both planes and convert the correctors to dipoles
S.Tomin, DESY, 11.2020
"""
from collections.abc import Iterable
from typing import Union, List, Type
import numpy as np
import copy
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.elements import Element, Monitor, Marker, Hcor, Vcor, Bend
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.optics import lattice_transfer_map
from ocelot.cpbd.beam import Particle
from ocelot.cpbd.track import lattice_track


def bump_4cors(lat: MagneticLattice, cor_list: List[Union[Hcor, Vcor]], marker: Union[Marker, Monitor],
                    x: float = 0.0001, xp: float = 0., energy: float = 14.) -> np.array:
    """
    Bump with 4 correctors.
    Function calculates correctors angles (strength) to make closed bump with (x, x') or (y, y') at the marker position.
    Calculated angles are applied to corresponding correctors (MagneticLattice is mutated).

    :param lat: MagneticLattice
    :param cor_list: list of 4 correctors, All for correctors must be in the same plane
    :param marker: Marker or Monitor. It must be between 2d and 3d corrector
    :param x: x or y beam coordinate at Marker position [m]
    :param xp: x' or y' beam coordinate at Marker position [rad]
    :param energy: Beam energy [GeV]
    :return: numpy array of corrector angles in [rad]
    """
    # lattice analysis, calculate R matrices between different devices
    if len(cor_list) != 4:
        raise TypeError("It must be 4 correctors")

    if len([cor for cor in cor_list if isinstance(cor, Hcor)]) == 4:
        x_idx, xp_idx = 0, 1
    elif len([cor for cor in cor_list if isinstance(cor, Vcor)]) == 4:
        x_idx, xp_idx = 2, 3
    else:
        raise TypeError("Not all correctors belong to Y- or X-plane")

    Rs = []
    sorted_list = [cor_list[0], cor_list[1], marker, cor_list[2], cor_list[3]]
    for i in range(4):
        sequence = lat.get_sequence_part(start=sorted_list[i], stop=sorted_list[i + 1])
        len_a = sequence[0].l
        len_b = sequence[-1].l
        sequence[0].l /= 2.
        sequence[-1].l /= 2.
        lat1 = MagneticLattice(sequence, method=lat.method)
        R1 = lattice_transfer_map(lat1, energy)
        Rs.append(R1)
        sequence[0].l = len_a
        sequence[-1].l = len_b

    R21 = np.dot(Rs[1], Rs[0])

    M = np.array([[R21[x_idx, xp_idx], Rs[1][x_idx, xp_idx]],
                  [R21[xp_idx, xp_idx], Rs[1][xp_idx, xp_idx]]])

    Minv = np.linalg.inv(M)
    X = np.array([x, xp])
    cor_strengths = np.dot(Minv, X)
    angle_1, angle_2 = cor_strengths

    R43 = np.dot(Rs[3], Rs[2])

    Xf = np.array([0., 0.])

    M43 = np.array([[R43[x_idx, x_idx], R43[x_idx, xp_idx]],
                    [R43[xp_idx, x_idx], R43[xp_idx, xp_idx]]])
    X4 = np.dot(M43, X)
    angle_3 = (Xf[0] - X4[0]) / Rs[3][x_idx, xp_idx]
    angle_4 = -(X4[1] + Rs[3][xp_idx, xp_idx] * angle_3 - Xf[1])
    a = np.array([angle_1, angle_2, angle_3, angle_4])
    for i, cor in enumerate(cor_list):
        cor.angle = a[i]
    return a


def convert_cors2dipoles(
    lat: MagneticLattice, cor_list: Iterable[Hcor | Vcor], energy: float = 10.,
) -> MagneticLattice:
    """Return a lattice with selected correctors replaced by bends.

    Track an on-axis particle from the lattice entrance at ``energy`` [GeV].
    Use its normalized transverse momenta just before and after each kick
    as small-angle estimates of the bend edge angles [rad]. Horizontal
    correctors use ``px``, vertical correctors use ``py`` and a π/2 roll.

    Select correctors by object identity. A missing or multiply placed
    corrector raises ``ValueError`` before tracking. The new sequence shares
    unselected elements with ``lat`` and preserves their order and tracking
    methods. Pass whole corrector objects. An observation or another
    element type raises ``TypeError``.

    Examples
    --------
    >>> import ocelot as ocl
    >>> from ocelot.utils.bump_utils import convert_cors2dipoles
    >>> d = ocl.Drift(l=1.)
    >>> h = ocl.Hcor(l=.2, angle=.001, eid="H1")
    >>> lat = ocl.MagneticLattice([d, h, d])
    >>> converted = convert_cors2dipoles(lat, [h], energy=1.)
    >>> isinstance(converted.sequence[1], ocl.Bend)
    True
    """
    selected: dict[int, Hcor | Vcor] = {}
    for corr in cor_list:
        if not isinstance(corr, (Hcor, Vcor)):
            raise TypeError("Pass Hcor or Vcor objects directly to convert_cors2dipoles().")
        selected[lat.resolve_element_index(corr)] = corr
    particles = lattice_track(lat, Particle(E=energy))
    sequence = list(lat.sequence)
    for index, corr in selected.items():
        # Snapshot 0 is the lattice entrance. Consecutive snapshots also
        # distinguish a thin kick from its neighbours at the same s.
        entrance, exit_ = particles[index], particles[index + 1]
        if isinstance(corr, Hcor):
            e1, e2, tilt = entrance.px, exit_.px, 0.
        else:
            e1, e2, tilt = entrance.py, exit_.py, np.pi / 2.
        sequence[index] = Bend(l=corr.l, angle=corr.angle, e1=e1, e2=e2, tilt=tilt, eid=corr.id)
    return MagneticLattice(sequence, method={})
