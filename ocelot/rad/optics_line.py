"""Ordered photon beamlines and the masks used for wave propagation."""

import logging
from collections.abc import Iterator, Sequence
from typing import TypeAlias, Union

from ocelot.rad.transfer_function import (
    ApertureEllipsMask, ApertureRectMask, LensMask, Mask, MirrorMask, PhaseDelayMask, PropMask,
    Prop_mMask,
)
from ocelot.rad.optics_elements import (
    ApertureEllips, ApertureRect, DispersiveSection, FreeSpace, ImperfectMirrorSurface, OpticsElement, ThinLens,
)

_logger = logging.getLogger(__name__)

_LinePart: TypeAlias = Union[OpticsElement, Sequence["_LinePart"]]


def flatten(*items: _LinePart) -> Iterator[OpticsElement]:
    """Yield elements from nested lists and tuples in propagation order."""
    for item in items:
        if isinstance(item, OpticsElement):
            yield item
        elif isinstance(item, (str, bytes)):
            raise TypeError("An optics line requires element objects, not names.")
        else:
            yield from flatten(*item)


class OpticsLine:
    """Select an inclusive section of a photon beamline and prepare its masks.

    An optics element can appear several times inside the line. A boundary
    must identify one placement by object identity. Use separate instances
    for identical components that need to serve as different boundaries.

    Examples
    --------
    >>> space = FreeSpace(l=1.)
    >>> lens = ThinLens(fx=2.)
    >>> line = OpticsLine([space, lens, space], start=lens)
    >>> line.sequence == [lens, space]
    True
    """

    def __init__(
        self,
        sequence: _LinePart,
        start: OpticsElement | None = None,
        stop: OpticsElement | None = None,
    ) -> None:
        """Resolve both boundaries in the flattened sequence before creating masks."""
        self.sequence = list(flatten(sequence))
        self.stop = stop
        self.start = start
        self.sequence = self.get_sequence_part(start, stop)
        self.update_optics_masks()

    def _boundary_index(self, element: OpticsElement, name: str) -> int:
        """Find the only placement of a photon element and name the argument on error."""
        indices = [i for i, candidate in enumerate(self.sequence) if candidate is element]
        if not indices:
            label = getattr(element, "eid", element)
            raise ValueError(f"{name} element '{label}' is not present in the optics line.")
        if len(indices) > 1:
            raise ValueError(
                f"{name} element '{element.eid}' appears at indices {indices}. "
                "Use a distinct element instance for the boundary."
            )
        return indices[0]

    def get_sequence_part(
        self, start: OpticsElement | None, stop: OpticsElement | None,
    ) -> list[OpticsElement]:
        """Return the elements from ``start`` through ``stop``, including both.

        A boundary of ``None`` extends to the corresponding end of the line.
        For example, ``line.get_sequence_part(None, lens)`` includes the lens.
        A missing or repeated boundary object raises ``ValueError``. Different
        elements may share an ID because the lookup uses object identity.
        """
        begin = 0 if start is None else self._boundary_index(start, "start")
        end = len(self.sequence) if stop is None else self._boundary_index(stop, "stop") + 1
        return self.sequence[begin:end]

    def update_optics_masks(self):
        for element in self.sequence:

            get_transfer_function(element)

    def estimate_mesh(self):
        for element in self.sequence:
            element.mesh = 0

def get_transfer_function(element):
    """
    Matchs OpticalElement object to its mask. Several masks can correspond to one OpticalElement object 
    The function rewrites OpticalElement object parameters to Mask object parameters
    
    :param element: OpticsElement class
    """
    element.mask = Mask()

    if element.__class__ is None:
        raise ValueError('Optics element must belong to the OpticsElement class')

    elif element.__class__ is FreeSpace: #implementation of several masks
        if element.method in ['PropMask', 'PropMask_kf', 'PropMask_kt']:
            if element.mx == 1 and element.my == 1:
                element.mask = PropMask(element.l, element.method)                
            elif element.mx != 1 and element.my != 1:
                element.mask = Prop_mMask(element.l, element.mx, element.my, element.method)
            else:
                ValueError("mx and my must be positive non-zero values")
        elif element.type == 'Fraunhofer_Propagator':
            _logger.warn('Fraunhofer Propagation method has not implemented yet')
            pass    
        elif element.type == 'Fresnel_Propagator':
            _logger.warn('Fresnel Propagation method has not implemented yet')          
            pass                               
        else:            
            raise ValueError('Propagator method can be PropMask (see Tutorials), Fraunhofer_Propagator or Fresnel_Propagator')    
        
    elif element.__class__ is ThinLens: 
        element.mask = LensMask(element.fx, element.fy)
  
    elif element.__class__ is ApertureRect: 
        element.mask = ApertureRectMask(element.lx, element.ly, element.cx, element.cy)
        
    elif element.__class__ is ApertureEllips: #no checked
        element.mask = ApertureEllipsMask(element.ax, element.ay, element.cx, element.cy)
        
    elif element.__class__ is DispersiveSection: #no checked
        element.mask = PhaseDelayMask(element.coeff, element.E_ph0)
        
    elif element.__class__ is ImperfectMirrorSurface: #no checked
        element.mask = MirrorMask(element.height_profile, element.hrms, element.angle, element.plane, element.lx, element.ly)

    else:
        raise ValueError('Optics element must belong to one of the child OpticsElement classes')
