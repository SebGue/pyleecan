"""Generated classes of the output sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.output import LUT``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .lut import LUT as LUT
    from .lut_dq import LUTdq as LUTdq
    from .lut_slip import LUTslip as LUTslip
    from .out_elec import OutElec as OutElec
    from .out_force import OutForce as OutForce
    from .out_geo import OutGeo as OutGeo
    from .out_geo_lam import OutGeoLam as OutGeoLam
    from .out_internal import OutInternal as OutInternal
    from .out_loss import OutLoss as OutLoss
    from .out_loss_model import OutLossModel as OutLossModel
    from .out_mag import OutMag as OutMag
    from .out_mag_elmer import OutMagElmer as OutMagElmer
    from .out_mag_femm import OutMagFEMM as OutMagFEMM
    from .out_post import OutPost as OutPost
    from .out_struct import OutStruct as OutStruct
    from .output import Output as Output
    from .xoutput import XOutput as XOutput

__all__ = [
    "LUT",
    "LUTdq",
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
