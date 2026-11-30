"""Generated classes of the geometry sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.geometry import Arc``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.geometry.arc import Arc as Arc
    from pyleecan.Classes_pydantic.geometry.arc1 import Arc1 as Arc1
    from pyleecan.Classes_pydantic.geometry.arc2 import Arc2 as Arc2
    from pyleecan.Classes_pydantic.geometry.arc3 import Arc3 as Arc3
    from pyleecan.Classes_pydantic.geometry.circle import Circle as Circle
    from pyleecan.Classes_pydantic.geometry.line import Line as Line
    from pyleecan.Classes_pydantic.geometry.polar_arc import PolarArc as PolarArc
    from pyleecan.Classes_pydantic.geometry.segment import Segment as Segment
    from pyleecan.Classes_pydantic.geometry.surf_line import SurfLine as SurfLine
    from pyleecan.Classes_pydantic.geometry.surf_ring import SurfRing as SurfRing
    from pyleecan.Classes_pydantic.geometry.surface import Surface as Surface
    from pyleecan.Classes_pydantic.geometry.trapeze import Trapeze as Trapeze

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
