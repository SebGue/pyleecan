"""Motor-CAD conversion rule: SlotM15 (inset parallel)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Converts motor-cad inset_parallel slot into pyleecan slotM15.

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
    Rbo = machine.rotor.get_Rbo()

    rule.unit_type = "ED"
    other_path_list = ["[Dimensions]", "Magnet_Arc_[ED]"]
    W1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    # In Pyleecan W1[m] and W0[rad]
    # In MC W1 = W0 [ED]

    # Set W1
    slot_width = (Rbo) * np.sin(W1 / 2)
    from typing import cast

    from pyleecan.slot.slot_m15 import SlotM15

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    slot = cast(SlotM15, machine.rotor.slot)
    slot.W1 = 2 * slot_width

    # Set Rtopm
    slot.Rtopm = Rbo

    point_dict = slot._comp_point_coordinate(lam=machine.rotor)
    ZM4 = point_dict["ZM4"]

    # set W0
    slot.W0 = 2 * np.arcsin((slot.W1 / 2) / abs(ZM4))

    return machine


def P_to_other(
    rule: RuleComplex,
    machine: Machine,
    other_dict: dict,
    other_unit_dict: dict | None = None,
) -> dict:
    """Conversion obj machine into dict.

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
