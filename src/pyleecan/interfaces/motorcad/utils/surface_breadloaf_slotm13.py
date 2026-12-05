"""Motor-CAD conversion rule: SlotM13 (surface breadloaf)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Converts the surface_breadloaf motor-cad slot into pyleecan slotM13.

    Parameters
    ----------
    rule : RuleComplex
        The complex conversion rule
    machine : Machine
        A pyleecan machine
    other_dict : dict
        A dict with the conversion obj machine
    other_unit_dict : dict
        dict with unit to make conversion (key: unit family, value: factor)

    Returns
    ---------
    machine : Machine
        A pyleecan machine
    """

    # Magnet arc is equivalent at W1 in ED
    rule.unit_type = "ED"
    other_path_list = ["[Dimensions]", "Magnet_Arc_[ED]"]
    W1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    rule.unit_type = "m"

    if "MagnetReduction" in other_dict["[Dimensions]"]:
        other_path_list = ["[Dimensions]", "MagnetReduction"]
        Red = rule.get_other(other_dict, other_path_list, other_unit_dict)

    else:
        Red = 0

    Rbo = machine.rotor.get_Rbo()

    slot_W1 = np.sqrt(2 * (Rbo) ** 2 * (1 - np.cos(W1)))
    from typing import cast

    from pyleecan.slot.slot_m13 import SlotM13

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    slot = cast(SlotM13, machine.rotor.slot)
    slot.W1 = slot_W1

    # set W0
    slot.W0 = slot_W1

    # correction value H1 (circular segment)
    c = slot.W0
    alpha = 2 * np.arcsin(c / (2 * Rbo))
    H = Rbo * (1 - np.cos(alpha / 2))
    slot.H1 = slot.H1 + H

    # define rtopm at max

    # alpha is the angle to rotate Z0 so ||Z1,Z10|| = W0
    alpha = float(np.arcsin(slot_W1 / (2 * Rbo)))

    Z1 = Rbo * np.exp(-1j * alpha)

    slot.Rtopm = abs(Z1)

    # point selection
    point_dict = slot._comp_point_coordinate(lam=machine.rotor)
    ZM0 = point_dict["ZM0"]
    ZM2 = point_dict["ZM2"]
    ZM3 = point_dict["ZM3"]
    ZM2 = ZM2 - Red
    ZM3 = ZM3 - Red

    x2 = ZM0
    y2 = 0
    x1 = ZM2.real
    y1 = ZM2.imag

    x3 = ZM3.real
    y3 = ZM3.imag

    # equation cercle with 3 points
    # coordonné du centre x
    x = -(
        (x3**2 - x2**2 + y3**2 - y2**2) / (2 * (y3 - y2))
        - (x2**2 - x1**2 + y2**2 - y1**2) / (2 * (y2 - y1))
    ) / (((x2 - x1) / (y2 - y1)) - ((x3 - x2) / (y3 - y2)))

    y = -((x2 - x1) * x / (y2 - y1)) + (
        (x2**2 - x1**2 + y2**2 - y1**2) / (2 * (y2 - y1))
    )

    Rtopm = np.sqrt((x1 - x) ** 2 + (y1 - y) ** 2)

    slot.Rtopm = Rtopm

    return machine


def P_to_other(
    rule: RuleComplex,
    machine: Machine,
    other_dict: dict,
    other_unit_dict: dict | None = None,
) -> dict:
    """Conversion obj machine in dict.

    Parameters
    ----------
    rule : RuleComplex
        The complex conversion rule
    machine : Machine
        A pyleecan machine
    other_dict : dict
        A dict with the conversion obj machine
    other_unit_dict : dict
        dict with unit to make conversion (key: unit family, value: factor)

    Returns
    ---------
    other_dict : dict
        A dict with the conversion obj machine
    """

    return other_dict
