from ocelot.common.geometry import thin_rotation_geometry
from ocelot.cpbd.elements.element import Element


class RotationAtom(Element):
    """Survey rotation with the identity tracking maps of a zero-length element."""

    def __init__(self, angle, rotation_matrix, eid=None):
        super().__init__(eid=eid)
        self.angle = angle
        self._rotation_matrix = rotation_matrix

    def get_transfer_geometry(self):
        return thin_rotation_geometry(self._rotation_matrix(self.angle))
