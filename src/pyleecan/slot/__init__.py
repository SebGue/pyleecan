"""Generated classes of the slot sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.slot import Hole``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.slot.hole import Hole
    from pyleecan.slot.hole_m50 import HoleM50
    from pyleecan.slot.hole_m51 import HoleM51
    from pyleecan.slot.hole_m52 import HoleM52
    from pyleecan.slot.hole_m52r import HoleM52R
    from pyleecan.slot.hole_m53 import HoleM53
    from pyleecan.slot.hole_m54 import HoleM54
    from pyleecan.slot.hole_m57 import HoleM57
    from pyleecan.slot.hole_m58 import HoleM58
    from pyleecan.slot.hole_m60 import HoleM60
    from pyleecan.slot.hole_m61 import HoleM61
    from pyleecan.slot.hole_m62 import HoleM62
    from pyleecan.slot.hole_m63 import HoleM63
    from pyleecan.slot.hole_m_lsrpm import HoleMLSRPM
    from pyleecan.slot.hole_mag import HoleMag
    from pyleecan.slot.hole_ud import HoleUD
    from pyleecan.slot.slot import Slot
    from pyleecan.slot.slot19 import Slot19
    from pyleecan.slot.slot_circ import SlotCirc
    from pyleecan.slot.slot_dc import SlotDC
    from pyleecan.slot.slot_m10 import SlotM10
    from pyleecan.slot.slot_m11 import SlotM11
    from pyleecan.slot.slot_m12 import SlotM12
    from pyleecan.slot.slot_m13 import SlotM13
    from pyleecan.slot.slot_m14 import SlotM14
    from pyleecan.slot.slot_m15 import SlotM15
    from pyleecan.slot.slot_m16 import SlotM16
    from pyleecan.slot.slot_m17 import SlotM17
    from pyleecan.slot.slot_m18 import SlotM18
    from pyleecan.slot.slot_m18_2 import SlotM18_2
    from pyleecan.slot.slot_m19 import SlotM19
    from pyleecan.slot.slot_ud import SlotUD
    from pyleecan.slot.slot_ud2 import SlotUD2
    from pyleecan.slot.slot_w10 import SlotW10
    from pyleecan.slot.slot_w11 import SlotW11
    from pyleecan.slot.slot_w11_2 import SlotW11_2
    from pyleecan.slot.slot_w12 import SlotW12
    from pyleecan.slot.slot_w13 import SlotW13
    from pyleecan.slot.slot_w14 import SlotW14
    from pyleecan.slot.slot_w15 import SlotW15
    from pyleecan.slot.slot_w16 import SlotW16
    from pyleecan.slot.slot_w21 import SlotW21
    from pyleecan.slot.slot_w22 import SlotW22
    from pyleecan.slot.slot_w23 import SlotW23
    from pyleecan.slot.slot_w24 import SlotW24
    from pyleecan.slot.slot_w25 import SlotW25
    from pyleecan.slot.slot_w26 import SlotW26
    from pyleecan.slot.slot_w27 import SlotW27
    from pyleecan.slot.slot_w28 import SlotW28
    from pyleecan.slot.slot_w29 import SlotW29
    from pyleecan.slot.slot_w30 import SlotW30
    from pyleecan.slot.slot_w60 import SlotW60
    from pyleecan.slot.slot_w61 import SlotW61
    from pyleecan.slot.slot_w62 import SlotW62
    from pyleecan.slot.slot_w63 import SlotW63
    from pyleecan.slot.slot_w_lsrpm import SlotWLSRPM
    from pyleecan.slot.ventilation_circ import VentilationCirc
    from pyleecan.slot.ventilation_polar import VentilationPolar
    from pyleecan.slot.ventilation_trap import VentilationTrap

__all__ = [
    "Hole",
    "HoleM50",
    "HoleM51",
    "HoleM52",
    "HoleM52R",
    "HoleM53",
    "HoleM54",
    "HoleM57",
    "HoleM58",
    "HoleM60",
    "HoleM61",
    "HoleM62",
    "HoleM63",
    "HoleMLSRPM",
    "HoleMag",
    "HoleUD",
    "Slot",
    "Slot19",
    "SlotCirc",
    "SlotDC",
    "SlotM10",
    "SlotM11",
    "SlotM12",
    "SlotM13",
    "SlotM14",
    "SlotM15",
    "SlotM16",
    "SlotM17",
    "SlotM18",
    "SlotM18_2",
    "SlotM19",
    "SlotUD",
    "SlotUD2",
    "SlotW10",
    "SlotW11",
    "SlotW11_2",
    "SlotW12",
    "SlotW13",
    "SlotW14",
    "SlotW15",
    "SlotW16",
    "SlotW21",
    "SlotW22",
    "SlotW23",
    "SlotW24",
    "SlotW25",
    "SlotW26",
    "SlotW27",
    "SlotW28",
    "SlotW29",
    "SlotW30",
    "SlotW60",
    "SlotW61",
    "SlotW62",
    "SlotW63",
    "SlotWLSRPM",
    "VentilationCirc",
    "VentilationPolar",
    "VentilationTrap",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Hole": "hole",
        "HoleM50": "hole_m50",
        "HoleM51": "hole_m51",
        "HoleM52": "hole_m52",
        "HoleM52R": "hole_m52r",
        "HoleM53": "hole_m53",
        "HoleM54": "hole_m54",
        "HoleM57": "hole_m57",
        "HoleM58": "hole_m58",
        "HoleM60": "hole_m60",
        "HoleM61": "hole_m61",
        "HoleM62": "hole_m62",
        "HoleM63": "hole_m63",
        "HoleMLSRPM": "hole_m_lsrpm",
        "HoleMag": "hole_mag",
        "HoleUD": "hole_ud",
        "Slot": "slot",
        "Slot19": "slot19",
        "SlotCirc": "slot_circ",
        "SlotDC": "slot_dc",
        "SlotM10": "slot_m10",
        "SlotM11": "slot_m11",
        "SlotM12": "slot_m12",
        "SlotM13": "slot_m13",
        "SlotM14": "slot_m14",
        "SlotM15": "slot_m15",
        "SlotM16": "slot_m16",
        "SlotM17": "slot_m17",
        "SlotM18": "slot_m18",
        "SlotM18_2": "slot_m18_2",
        "SlotM19": "slot_m19",
        "SlotUD": "slot_ud",
        "SlotUD2": "slot_ud2",
        "SlotW10": "slot_w10",
        "SlotW11": "slot_w11",
        "SlotW11_2": "slot_w11_2",
        "SlotW12": "slot_w12",
        "SlotW13": "slot_w13",
        "SlotW14": "slot_w14",
        "SlotW15": "slot_w15",
        "SlotW16": "slot_w16",
        "SlotW21": "slot_w21",
        "SlotW22": "slot_w22",
        "SlotW23": "slot_w23",
        "SlotW24": "slot_w24",
        "SlotW25": "slot_w25",
        "SlotW26": "slot_w26",
        "SlotW27": "slot_w27",
        "SlotW28": "slot_w28",
        "SlotW29": "slot_w29",
        "SlotW30": "slot_w30",
        "SlotW60": "slot_w60",
        "SlotW61": "slot_w61",
        "SlotW62": "slot_w62",
        "SlotW63": "slot_w63",
        "SlotWLSRPM": "slot_w_lsrpm",
        "VentilationCirc": "ventilation_circ",
        "VentilationPolar": "ventilation_polar",
        "VentilationTrap": "ventilation_trap",
    },
)
