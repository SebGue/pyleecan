"""Generated classes of the geometry sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.geometry import Arc``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .arc import Arc as Arc
    from .arc_1 import Arc1 as Arc1
    from .arc_2 import Arc2 as Arc2
    from .arc_3 import Arc3 as Arc3
    from .circle import Circle as Circle
    from .line import Line as Line
    from .polar_arc import PolarArc as PolarArc
    from .segment import Segment as Segment
    from .surf_line import SurfLine as SurfLine
    from .surf_ring import SurfRing as SurfRing
    from .surface import Surface as Surface
    from .trapeze import Trapeze as Trapeze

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
        "Arc1": "arc_1",
        "Arc2": "arc_2",
        "Arc3": "arc_3",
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
