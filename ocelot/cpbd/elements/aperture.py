import numpy as np

from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.elements.aperture_atom import ApertureAtom
from ocelot.cpbd.transformations.transfer_map import TransferMap
from ocelot.cpbd.transformations.second_order import SecondTM


class Aperture(OpticElement):
    """Zero-length aperture with horizontal and vertical half-widths in metres.

    Set ``type="rect"`` for a rectangle or ``type="ellipt"`` for an ellipse.
    The centre is at ``(dx, dy)`` and the half-widths are ``xmax`` and ``ymax``.
    Use a distinct aperture object at each location and call
    ``Navigator.activate_apertures()`` before tracking to apply the cuts.
    """
    default_tm = TransferMap
    supported_tms = {TransferMap, SecondTM}
    def __init__(self, xmax=np.inf, ymax=np.inf, dx=0, dy=0, type="rect", eid=None, tm=None, **kwargs):
        super().__init__(ApertureAtom(xmax=xmax, ymax=ymax, dx=dx, dy=dy, type=type, eid=eid, **kwargs), tm=tm)
