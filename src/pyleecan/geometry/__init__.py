"""Generated classes of the geometry sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.geometry import Arc``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.geometry.arc import Arc
    from pyleecan.geometry.arc1 import Arc1
    from pyleecan.geometry.arc2 import Arc2
    from pyleecan.geometry.arc3 import Arc3
    from pyleecan.geometry.circle import Circle
    from pyleecan.geometry.line import Line
    from pyleecan.geometry.polar_arc import PolarArc
    from pyleecan.geometry.segment import Segment
    from pyleecan.geometry.surf_line import SurfLine
    from pyleecan.geometry.surf_ring import SurfRing
    from pyleecan.geometry.surface import Surface
    from pyleecan.geometry.trapeze import Trapeze

__all__ = [
    "Arc",
    "Arc1",
    "Arc2",
    "Arc3",
    "Circle",
    "Line",
    "PolarArc",
    "Segment",
    "SurfLine",
    "SurfRing",
    "Surface",
    "Trapeze",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Arc": "arc",
        "Arc1": "arc1",
        "Arc2": "arc2",
        "Arc3": "arc3",
        "Circle": "circle",
        "Line": "line",
        "PolarArc": "polar_arc",
        "Segment": "segment",
        "SurfLine": "surf_line",
        "SurfRing": "surf_ring",
        "Surface": "surface",
        "Trapeze": "trapeze",
    },
)
