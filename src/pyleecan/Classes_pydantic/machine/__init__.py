"""Generated classes of the machine sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.machine import Bore``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .bore import Bore as Bore
    from .bore_flower import BoreFlower as BoreFlower
    from .bore_lsrpm import BoreLSRPM as BoreLSRPM
    from .bore_sine_pole import BoreSinePole as BoreSinePole
    from .bore_ud import BoreUD as BoreUD
    from .cond_type_11 import CondType11 as CondType11
    from .cond_type_12 import CondType12 as CondType12
    from .cond_type_13 import CondType13 as CondType13
    from .cond_type_21 import CondType21 as CondType21
    from .cond_type_22 import CondType22 as CondType22
    from .conductor import Conductor as Conductor
    from .end_winding import EndWinding as EndWinding
    from .end_winding_circ import EndWindingCirc as EndWindingCirc
    from .end_winding_rect import EndWindingRect as EndWindingRect
    from .frame import Frame as Frame
    from .frame_bar import FrameBar as FrameBar
    from .lam_h import LamH as LamH
    from .lam_hole import LamHole as LamHole
    from .lam_hole_ns import LamHoleNS as LamHoleNS
    from .lam_slot import LamSlot as LamSlot
    from .lam_slot_m import LamSlotM as LamSlotM
    from .lam_slot_mag import LamSlotMag as LamSlotMag
    from .lam_slot_mag_ns import LamSlotMagNS as LamSlotMagNS
    from .lam_slot_multi import LamSlotMulti as LamSlotMulti
    from .lam_slot_multi_wind import LamSlotMultiWind as LamSlotMultiWind
    from .lam_slot_wind import LamSlotWind as LamSlotWind
    from .lam_squirrel_cage import LamSquirrelCage as LamSquirrelCage
    from .lam_squirrel_cage_mag import LamSquirrelCageMag as LamSquirrelCageMag
    from .lamination import Lamination as Lamination
    from .machine import Machine as Machine
    from .machine_async import MachineAsync as MachineAsync
    from .machine_dfim import MachineDFIM as MachineDFIM
    from .machine_ipmsm import MachineIPMSM as MachineIPMSM
    from .machine_lspm import MachineLSPM as MachineLSPM
    from .machine_scim import MachineSCIM as MachineSCIM
    from .machine_sipmsm import MachineSIPMSM as MachineSIPMSM
    from .machine_srm import MachineSRM as MachineSRM
    from .machine_sy_rm import MachineSyRM as MachineSyRM
    from .machine_sync import MachineSync as MachineSync
    from .machine_ud import MachineUD as MachineUD
    from .machine_wrsm import MachineWRSM as MachineWRSM
    from .magnet import Magnet as Magnet
    from .notch import Notch as Notch
    from .notch_even_dist import NotchEvenDist as NotchEvenDist
    from .shaft import Shaft as Shaft
    from .skew import Skew as Skew
    from .winding import Winding as Winding
    from .winding_sc import WindingSC as WindingSC
    from .winding_ud import WindingUD as WindingUD

__all__ = [
    "Bore",
    "BoreFlower",
    "BoreLSRPM",
    "BoreSinePole",
    "BoreUD",
    "CondType11",
    "CondType12",
    "CondType13",
    "CondType21",
    "CondType22",
    "Conductor",
    "EndWinding",
    "EndWindingCirc",
    "EndWindingRect",
    "Frame",
    "FrameBar",
    "LamH",
    "LamHole",
    "LamHoleNS",
    "LamSlot",
    "LamSlotM",
    "LamSlotMag",
    "LamSlotMagNS",
    "LamSlotMulti",
    "LamSlotMultiWind",
    "LamSlotWind",
    "LamSquirrelCage",
    "LamSquirrelCageMag",
    "Lamination",
    "Machine",
    "MachineAsync",
    "MachineDFIM",
    "MachineIPMSM",
    "MachineLSPM",
    "MachineSCIM",
    "MachineSIPMSM",
    "MachineSRM",
    "MachineSyRM",
    "MachineSync",
    "MachineUD",
    "MachineWRSM",
    "Magnet",
    "Notch",
    "NotchEvenDist",
    "Shaft",
    "Skew",
    "Winding",
    "WindingSC",
    "WindingUD",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Bore": "bore",
        "BoreFlower": "bore_flower",
        "BoreLSRPM": "bore_lsrpm",
        "BoreSinePole": "bore_sine_pole",
        "BoreUD": "bore_ud",
        "CondType11": "cond_type_11",
        "CondType12": "cond_type_12",
        "CondType13": "cond_type_13",
        "CondType21": "cond_type_21",
        "CondType22": "cond_type_22",
        "Conductor": "conductor",
        "EndWinding": "end_winding",
        "EndWindingCirc": "end_winding_circ",
        "EndWindingRect": "end_winding_rect",
        "Frame": "frame",
        "FrameBar": "frame_bar",
        "LamH": "lam_h",
        "LamHole": "lam_hole",
        "LamHoleNS": "lam_hole_ns",
        "LamSlot": "lam_slot",
        "LamSlotM": "lam_slot_m",
        "LamSlotMag": "lam_slot_mag",
        "LamSlotMagNS": "lam_slot_mag_ns",
        "LamSlotMulti": "lam_slot_multi",
        "LamSlotMultiWind": "lam_slot_multi_wind",
        "LamSlotWind": "lam_slot_wind",
        "LamSquirrelCage": "lam_squirrel_cage",
        "LamSquirrelCageMag": "lam_squirrel_cage_mag",
        "Lamination": "lamination",
        "Machine": "machine",
        "MachineAsync": "machine_async",
        "MachineDFIM": "machine_dfim",
        "MachineIPMSM": "machine_ipmsm",
        "MachineLSPM": "machine_lspm",
        "MachineSCIM": "machine_scim",
        "MachineSIPMSM": "machine_sipmsm",
        "MachineSRM": "machine_srm",
        "MachineSyRM": "machine_sy_rm",
        "MachineSync": "machine_sync",
        "MachineUD": "machine_ud",
        "MachineWRSM": "machine_wrsm",
        "Magnet": "magnet",
        "Notch": "notch",
        "NotchEvenDist": "notch_even_dist",
        "Shaft": "shaft",
        "Skew": "skew",
        "Winding": "winding",
        "WindingSC": "winding_sc",
        "WindingUD": "winding_ud",
    },
)
