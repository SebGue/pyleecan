"""Generated classes of the force sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.force import Force``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.force.force import Force
    from pyleecan.force.force_mt import ForceMT
    from pyleecan.force.force_tensor import ForceTensor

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
