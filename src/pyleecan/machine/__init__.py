"""Generated classes of the machine sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.machine import Bore``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.machine.bore import Bore
    from pyleecan.machine.bore_flower import BoreFlower
    from pyleecan.machine.bore_lsrpm import BoreLSRPM
    from pyleecan.machine.bore_sine_pole import BoreSinePole
    from pyleecan.machine.bore_ud import BoreUD
    from pyleecan.machine.cond_type11 import CondType11
    from pyleecan.machine.cond_type12 import CondType12
    from pyleecan.machine.cond_type13 import CondType13
    from pyleecan.machine.cond_type21 import CondType21
    from pyleecan.machine.cond_type22 import CondType22
    from pyleecan.machine.conductor import Conductor
    from pyleecan.machine.dxf_import import DXFImport
    from pyleecan.machine.end_winding import EndWinding
    from pyleecan.machine.end_winding_circ import EndWindingCirc
    from pyleecan.machine.end_winding_rect import EndWindingRect
    from pyleecan.machine.frame import Frame
    from pyleecan.machine.frame_bar import FrameBar
    from pyleecan.machine.lam_h import LamH
    from pyleecan.machine.lam_hole import LamHole
    from pyleecan.machine.lam_hole_ns import LamHoleNS
    from pyleecan.machine.lam_slot import LamSlot
    from pyleecan.machine.lam_slot_m import LamSlotM
    from pyleecan.machine.lam_slot_mag import LamSlotMag
    from pyleecan.machine.lam_slot_mag_ns import LamSlotMagNS
    from pyleecan.machine.lam_slot_multi import LamSlotMulti
    from pyleecan.machine.lam_slot_multi_wind import LamSlotMultiWind
    from pyleecan.machine.lam_slot_wind import LamSlotWind
    from pyleecan.machine.lam_squirrel_cage import LamSquirrelCage
    from pyleecan.machine.lam_squirrel_cage_mag import LamSquirrelCageMag
    from pyleecan.machine.lamination import Lamination
    from pyleecan.machine.machine import Machine
    from pyleecan.machine.machine_async import MachineAsync
    from pyleecan.machine.machine_dfim import MachineDFIM
    from pyleecan.machine.machine_ipmsm import MachineIPMSM
    from pyleecan.machine.machine_lspm import MachineLSPM
    from pyleecan.machine.machine_scim import MachineSCIM
    from pyleecan.machine.machine_sipmsm import MachineSIPMSM
    from pyleecan.machine.machine_srm import MachineSRM
    from pyleecan.machine.machine_sync import MachineSync
    from pyleecan.machine.machine_syrm import MachineSyRM
    from pyleecan.machine.machine_ud import MachineUD
    from pyleecan.machine.machine_wrsm import MachineWRSM
    from pyleecan.machine.magnet import Magnet
    from pyleecan.machine.notch import Notch
    from pyleecan.machine.notch_even_dist import NotchEvenDist
    from pyleecan.machine.shaft import Shaft
    from pyleecan.machine.skew import Skew
    from pyleecan.machine.winding import Winding
    from pyleecan.machine.winding_sc import WindingSC
    from pyleecan.machine.winding_ud import WindingUD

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
    "DXFImport",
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
        "CondType11": "cond_type11",
        "CondType12": "cond_type12",
        "CondType13": "cond_type13",
        "CondType21": "cond_type21",
        "CondType22": "cond_type22",
        "Conductor": "conductor",
        "DXFImport": "dxf_import",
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
        "MachineSync": "machine_sync",
        "MachineSyRM": "machine_syrm",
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
