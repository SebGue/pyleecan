"""Motor-CAD conversion rule: SlotW62 (salient pole)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Conversion of the slot salient_pole (motor-cad) into the slotW62 (pyleecan).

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
    other_path_list = ["[Dimensions]", "Pole_Tip_Depth"]
    H1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    Rbo = machine.rotor.get_Rbo()

    from typing import cast

    from pyleecan.slot.slot_w62 import SlotW62

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    slot = cast(SlotW62, machine.rotor.slot)
    slot.H1 = H1
    point_dict = slot._comp_point_coordinate(lam=machine.rotor)

    Z1 = Rbo * np.exp(-1j * 0)
    Z7 = point_dict["Z7"]

    H = abs(Z7.real - Z1.real)

    slot.H1 = H1 - H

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
