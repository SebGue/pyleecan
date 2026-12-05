"""Motor-CAD conversion rule: HoleM61 (interior U shape)."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Converts interior_U_shape motor-cad slot into pyleecan holeM61.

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

    if isinstance(rule.param_dict["hole_id"], int):
        hole_id = rule.param_dict["hole_id"]
    else:
        ValueError("hole_id isn't int")

    rule.unit_type = "m"
    other_path_list = ["[Dimensions]", "Magnet_Inner_Diameter"]
    H1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    Rbo = machine.rotor.get_Rbo()

    rule.unit_type = "m"
    other_path_list = ["[Dimensions]", "Magnet_Layer_Gap_Inner"]
    h = rule.get_other(other_dict, other_path_list, other_unit_dict)

    rule.unit_type = "m"
    other_path_list = ["[Dimensions]", "Magnet_Thickness"]
    h1 = rule.get_other(other_dict, other_path_list, other_unit_dict)

    # In MC length of magnet is defined in % of the length of hole
    # In Pyleecan W1[m] and W2[m]
    # Set H0
    from typing import cast

    from pyleecan.slot.hole_m61 import HoleM61

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    hole = cast(HoleM61, machine.rotor.hole[hole_id])
    hole.H0 = Rbo - H1 / 2 - hole_id * (h + h1)

    point_dict = hole._comp_point_coordinate(lam=machine.rotor)
    Z2 = point_dict["Z2"]
    Z3 = point_dict["Z3"]
    Z4 = point_dict["Z4"]

    # Set W2
    rule.unit_type = ""
    other_path_list = ["[Dimensions]", "Magnet_Fill_Outer"]
    P2 = rule.get_other(other_dict, other_path_list, other_unit_dict)
    if P2 == 0:
        hole.W2 = None
    else:
        hole.W2 = abs(Z4 - Z3) * P2 / 100

    # Set W1
    rule.unit_type = ""
    other_path_list = ["[Dimensions]", "Magnet_Fill_Inner"]
    P1 = rule.get_other(other_dict, other_path_list, other_unit_dict)
    if P1 == 0:
        hole.W1 = None
    else:
        hole.W1 = abs(Z3 - Z2) * P1 / 100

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
