"""Classes of the mechanics sub-package (mechanical model).

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.mechanics import Mode``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.mechanics.mechanics import Mechanics
    from pyleecan.mechanics.mode import Mode
    from pyleecan.mechanics.stress import Stress
    from pyleecan.mechanics.stress_elmer import StressElmer

__all__ = [
    "Mechanics",
    "Mode",
    "Stress",
    "StressElmer",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Mechanics": "mechanics",
        "Mode": "mode",
        "Stress": "stress",
        "StressElmer": "stress_elmer",
    },
)
