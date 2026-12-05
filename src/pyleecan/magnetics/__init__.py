"""Generated classes of the magnetics sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.magnetics import MagElmer``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.magnetics.mag_elmer import MagElmer
    from pyleecan.magnetics.mag_femm import MagFEMM
    from pyleecan.magnetics.mag_lut import MagLUT
    from pyleecan.magnetics.mag_lut_dq import MagLUTdq
    from pyleecan.magnetics.magnetics import Magnetics

__all__ = [
    "MagElmer",
    "MagFEMM",
    "MagLUT",
    "MagLUTdq",
    "Magnetics",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "MagElmer": "mag_elmer",
        "MagFEMM": "mag_femm",
        "MagLUT": "mag_lut",
        "MagLUTdq": "mag_lut_dq",
        "Magnetics": "magnetics",
    },
)
