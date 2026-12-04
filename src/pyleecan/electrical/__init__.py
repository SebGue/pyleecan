"""Generated classes of the electrical sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.electrical import Drive``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.electrical.drive import Drive
    from pyleecan.electrical.drive_wave import DriveWave
    from pyleecan.electrical.eec import EEC
    from pyleecan.electrical.eec_pmsm import EEC_PMSM
    from pyleecan.electrical.eec_scim import EEC_SCIM
    from pyleecan.electrical.elec_lut_dq import ElecLUTdq
    from pyleecan.electrical.elec_lut_slip import ElecLUTslip
    from pyleecan.electrical.electrical import Electrical

__all__ = [
    "Drive",
    "DriveWave",
    "EEC",
    "EEC_PMSM",
    "EEC_SCIM",
    "ElecLUTdq",
    "ElecLUTslip",
    "Electrical",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Drive": "drive",
        "DriveWave": "drive_wave",
        "EEC": "eec",
        "EEC_PMSM": "eec_pmsm",
        "EEC_SCIM": "eec_scim",
        "ElecLUTdq": "elec_lut_dq",
        "ElecLUTslip": "elec_lut_slip",
        "Electrical": "electrical",
    },
)
