"""Generated classes of the structural sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.structural import Mode``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.structural.mode import Mode
    from pyleecan.structural.struct_elmer import StructElmer
    from pyleecan.structural.structural import Structural

__all__ = [
    "Mode",
    "StructElmer",
    "Structural",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Mode": "mode",
        "StructElmer": "struct_elmer",
        "Structural": "structural",
    },
)
