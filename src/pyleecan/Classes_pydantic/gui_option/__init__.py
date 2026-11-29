"""Generated classes of the gui_option sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.gui_option import GUIOption``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.gui_option.gui_option import GUIOption as GUIOption
    from pyleecan.Classes_pydantic.gui_option.unit import Unit as Unit

__all__ = [
    "GUIOption",
    "Unit",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "GUIOption": "gui_option",
        "Unit": "unit",
    },
)
