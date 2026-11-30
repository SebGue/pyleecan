"""Generated classes of the machine sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.machine import Bore``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.machine.bore import Bore as Bore
    from pyleecan.Classes_pydantic.machine.bore_flower import BoreFlower as BoreFlower
    from pyleecan.Classes_pydantic.machine.bore_lsrpm import BoreLSRPM as BoreLSRPM
    from pyleecan.Classes_pydantic.machine.bore_sine_pole import BoreSinePole as BoreSinePole
    from pyleecan.Classes_pydantic.machine.bore_ud import BoreUD as BoreUD
    from pyleecan.Classes_pydantic.machine.cond_type11 import CondType11 as CondType11
    from pyleecan.Classes_pydantic.machine.cond_type12 import CondType12 as CondType12
    from pyleecan.Classes_pydantic.machine.cond_type13 import CondType13 as CondType13
    from pyleecan.Classes_pydantic.machine.cond_type21 import CondType21 as CondType21
    from pyleecan.Classes_pydantic.machine.cond_type22 import CondType22 as CondType22
    from pyleecan.Classes_pydantic.machine.conductor import Conductor as Conductor
    from pyleecan.Classes_pydantic.machine.end_winding import EndWinding as EndWinding
    from pyleecan.Classes_pydantic.machine.end_winding_circ import EndWindingCirc as EndWindingCirc
    from pyleecan.Classes_pydantic.machine.end_winding_rect import EndWindingRect as EndWindingRect
    from pyleecan.Classes_pydantic.machine.frame import Frame as Frame
    from pyleecan.Classes_pydantic.machine.frame_bar import FrameBar as FrameBar
    from pyleecan.Classes_pydantic.machine.lam_h import LamH as LamH
    from pyleecan.Classes_pydantic.machine.lam_hole import LamHole as LamHole
    from pyleecan.Classes_pydantic.machine.lam_hole_ns import LamHoleNS as LamHoleNS
    from pyleecan.Classes_pydantic.machine.lam_slot import LamSlot as LamSlot
    from pyleecan.Classes_pydantic.machine.lam_slot_m import LamSlotM as LamSlotM
    from pyleecan.Classes_pydantic.machine.lam_slot_mag import LamSlotMag as LamSlotMag
    from pyleecan.Classes_pydantic.machine.lam_slot_mag_ns import LamSlotMagNS as LamSlotMagNS
    from pyleecan.Classes_pydantic.machine.lam_slot_multi import LamSlotMulti as LamSlotMulti
    from pyleecan.Classes_pydantic.machine.lam_slot_multi_wind import LamSlotMultiWind as LamSlotMultiWind
    from pyleecan.Classes_pydantic.machine.lam_slot_wind import LamSlotWind as LamSlotWind
    from pyleecan.Classes_pydantic.machine.lam_squirrel_cage import LamSquirrelCage as LamSquirrelCage
    from pyleecan.Classes_pydantic.machine.lam_squirrel_cage_mag import LamSquirrelCageMag as LamSquirrelCageMag
    from pyleecan.Classes_pydantic.machine.lamination import Lamination as Lamination
    from pyleecan.Classes_pydantic.machine.machine import Machine as Machine
    from pyleecan.Classes_pydantic.machine.machine_async import MachineAsync as MachineAsync
    from pyleecan.Classes_pydantic.machine.machine_dfim import MachineDFIM as MachineDFIM
    from pyleecan.Classes_pydantic.machine.machine_ipmsm import MachineIPMSM as MachineIPMSM
    from pyleecan.Classes_pydantic.machine.machine_lspm import MachineLSPM as MachineLSPM
    from pyleecan.Classes_pydantic.machine.machine_scim import MachineSCIM as MachineSCIM
    from pyleecan.Classes_pydantic.machine.machine_sipmsm import MachineSIPMSM as MachineSIPMSM
    from pyleecan.Classes_pydantic.machine.machine_srm import MachineSRM as MachineSRM
    from pyleecan.Classes_pydantic.machine.machine_sync import MachineSync as MachineSync
    from pyleecan.Classes_pydantic.machine.machine_syrm import MachineSyRM as MachineSyRM
    from pyleecan.Classes_pydantic.machine.machine_ud import MachineUD as MachineUD
    from pyleecan.Classes_pydantic.machine.machine_wrsm import MachineWRSM as MachineWRSM
    from pyleecan.Classes_pydantic.machine.magnet import Magnet as Magnet
    from pyleecan.Classes_pydantic.machine.notch import Notch as Notch
    from pyleecan.Classes_pydantic.machine.notch_even_dist import NotchEvenDist as NotchEvenDist
    from pyleecan.Classes_pydantic.machine.shaft import Shaft as Shaft
    from pyleecan.Classes_pydantic.machine.skew import Skew as Skew
    from pyleecan.Classes_pydantic.machine.winding import Winding as Winding
    from pyleecan.Classes_pydantic.machine.winding_sc import WindingSC as WindingSC
    from pyleecan.Classes_pydantic.machine.winding_ud import WindingUD as WindingUD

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
        "CondType11": "cond_type11",
        "CondType12": "cond_type12",
        "CondType13": "cond_type13",
        "CondType21": "cond_type21",
        "CondType22": "cond_type22",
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
