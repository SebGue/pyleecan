"""Generated classes of the magnetics sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.magnetics import MagElmer``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.magnetics.mag_elmer import MagElmer as MagElmer
    from pyleecan.Classes_pydantic.magnetics.mag_femm import MagFEMM as MagFEMM
    from pyleecan.Classes_pydantic.magnetics.magnetics import Magnetics as Magnetics

__all__ = [
    "MagElmer",
    "MagFEMM",
    "Magnetics",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "MagElmer": "mag_elmer",
        "MagFEMM": "mag_femm",
        "Magnetics": "magnetics",
    },
)
