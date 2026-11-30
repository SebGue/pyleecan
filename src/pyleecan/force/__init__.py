"""Generated classes of the force sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.force import Force``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.force.force import Force as Force
    from pyleecan.Classes_pydantic.force.force_mt import ForceMT as ForceMT
    from pyleecan.Classes_pydantic.force.force_tensor import ForceTensor as ForceTensor

__all__ = [
    "Force",
    "ForceMT",
    "ForceTensor",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Force": "force",
        "ForceMT": "force_mt",
        "ForceTensor": "force_tensor",
    },
)
