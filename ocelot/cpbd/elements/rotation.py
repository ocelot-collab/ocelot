from ocelot.common.geometry import get_bend_matrix, get_tilt_matrix
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.elements.rotation_atom import RotationAtom
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.cpbd.transformations.transfer_map import TransferMap


class SRot(OpticElement):
    """Roll the downstream survey frame about the local longitudinal axis.

    From aligned axes, ``angle`` radians gives PSI = +angle. This zero-length
    element follows the EuXFEL survey-only convention with identity particle maps.
    """

    default_tm = TransferMap
    supported_tms = {TransferMap, SecondTM}

    def __init__(self, angle=0.0, eid=None):
        super().__init__(RotationAtom(angle, get_tilt_matrix, eid=eid))


class YRot(OpticElement):
    """Turn the downstream survey frame about the local vertical axis.

    From aligned axes, ``angle`` radians gives THETA = -angle. This zero-length
    element follows the EuXFEL survey-only convention with identity particle maps.
    """

    default_tm = TransferMap
    supported_tms = {TransferMap, SecondTM}

    def __init__(self, angle=0.0, eid=None):
        super().__init__(RotationAtom(angle, get_bend_matrix, eid=eid))
