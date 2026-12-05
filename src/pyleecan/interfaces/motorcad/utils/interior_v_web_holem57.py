"""Motor-CAD conversion rule: HoleM57 (interior V web)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Converts interior_V_webe motor-cad slot into pyleecan holeM57.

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

    # selection hole_id
    if isinstance(rule.param_dict["hole_id"], int):
        hole_id = rule.param_dict["hole_id"]
    else:
        ValueError("hole_id isn't int")

    rule.unit_type = "m"
    other_path_list = ["[Dimensions]", f"MagnetSeparation_Array[{hole_id}]"]
    W = rule.get_other(other_dict, other_path_list, other_unit_dict)

    from typing import cast

    from pyleecan.slot.hole_m57 import HoleM57

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    hole = cast(HoleM57, machine.rotor.hole[hole_id])
    point_dict = hole._comp_point_coordinate(lam=machine.rotor)
    Z9 = point_dict["Z9"]
    Z4 = point_dict["Z4"]

    # In Pyleecan to place magnet, W2 is set on top of the slot, contrary to MC equivalent at W2 is set at the bottom
    # Set W2
    hole.W2 = abs(Z9 - Z4) - hole.W4 - (((W - hole.W1) / 2) / np.sin(hole.W0 / 2))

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
