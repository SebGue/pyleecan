"""Motor-CAD conversion rule: SlotM12 (inset breadloaf)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Converts motor-cad inset_breadloaf slot into pyleecanc slotM12.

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
    rule.unit_type = "m"
    other_path_list = ["[Dimensions]", "Magnet_Thickness"]
    H1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    rule.unit_type = "ED"
    other_path_list = ["[Dimensions]", "Magnet_Arc_[ED]"]
    W1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    Rbo = machine.rotor.get_Rbo()

    # We set H0, to be able to call the comp_point_coordiante and obtain the true value of H0
    slot_width = (Rbo - H1) * np.sin(W1 / 2)
    from typing import cast

    from pyleecan.slot.slot_m12 import SlotM12

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    slot = cast(SlotM12, machine.rotor.slot)
    slot.W1 = 2 * slot_width
    slot.W0 = 2 * slot_width
    slot.H0 = H1

    point_dict = slot._comp_point_coordinate(lam=machine.rotor)
    Z1 = point_dict["ZM1"]
    Z2 = point_dict["ZM2"]

    slot.H0 = abs(Z2 - Z1)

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
