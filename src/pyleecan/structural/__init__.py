"""Generated classes of the structural sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.structural import Mode``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.structural.mode import Mode as Mode
    from pyleecan.Classes_pydantic.structural.struct_elmer import StructElmer as StructElmer
    from pyleecan.Classes_pydantic.structural.structural import Structural as Structural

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
