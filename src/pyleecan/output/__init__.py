"""Generated classes of the output sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.output import LUT``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.output.lut import LUT
    from pyleecan.output.lut_dq import LUTdq
    from pyleecan.output.lut_dq_grid import LUTdqGrid
    from pyleecan.output.lut_slip import LUTslip
    from pyleecan.output.out_elec import OutElec
    from pyleecan.output.out_force import OutForce
    from pyleecan.output.out_geo import OutGeo
    from pyleecan.output.out_geo_lam import OutGeoLam
    from pyleecan.output.out_internal import OutInternal
    from pyleecan.output.out_loss import OutLoss
    from pyleecan.output.out_loss_model import OutLossModel
    from pyleecan.output.out_mag import OutMag
    from pyleecan.output.out_mag_elmer import OutMagElmer
    from pyleecan.output.out_mag_femm import OutMagFEMM
    from pyleecan.output.out_post import OutPost
    from pyleecan.output.out_struct import OutStruct
    from pyleecan.output.output import Output
    from pyleecan.output.xoutput import XOutput

__all__ = [
    "LUT",
    "LUTdq",
    "LUTdqGrid",
    "LUTslip",
    "OutElec",
    "OutForce",
    "OutGeo",
    "OutGeoLam",
    "OutInternal",
    "OutLoss",
    "OutLossModel",
    "OutMag",
    "OutMagElmer",
    "OutMagFEMM",
    "OutPost",
    "OutStruct",
    "Output",
    "XOutput",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "LUT": "lut",
        "LUTdq": "lut_dq",
        "LUTdqGrid": "lut_dq_grid",
        "LUTslip": "lut_slip",
        "OutElec": "out_elec",
        "OutForce": "out_force",
        "OutGeo": "out_geo",
        "OutGeoLam": "out_geo_lam",
        "OutInternal": "out_internal",
        "OutLoss": "out_loss",
        "OutLossModel": "out_loss_model",
        "OutMag": "out_mag",
        "OutMagElmer": "out_mag_elmer",
        "OutMagFEMM": "out_mag_femm",
        "OutPost": "out_post",
        "OutStruct": "out_struct",
        "Output": "output",
        "XOutput": "xoutput",
    },
)
