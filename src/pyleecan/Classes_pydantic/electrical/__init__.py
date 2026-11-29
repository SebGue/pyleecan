"""Generated classes of the electrical sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.electrical import Drive``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .drive import Drive as Drive
    from .drive_wave import DriveWave as DriveWave
    from .eec import EEC as EEC
    from .eec_lsrpm import EEC_LSRPM as EEC_LSRPM
    from .eec_pmsm import EEC_PMSM as EEC_PMSM
    from .eec_scim import EEC_SCIM as EEC_SCIM
    from .elec_lut_dq import ElecLUTdq as ElecLUTdq
    from .electrical import Electrical as Electrical

__all__ = [
    "Drive",
    "DriveWave",
    "EEC",
    "EEC_LSRPM",
    "EEC_PMSM",
    "EEC_SCIM",
    "ElecLUTdq",
    "Electrical",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Drive": "drive",
        "DriveWave": "drive_wave",
        "EEC": "eec",
        "EEC_LSRPM": "eec_lsrpm",
        "EEC_PMSM": "eec_pmsm",
        "EEC_SCIM": "eec_scim",
        "ElecLUTdq": "elec_lut_dq",
        "Electrical": "electrical",
    },
)
