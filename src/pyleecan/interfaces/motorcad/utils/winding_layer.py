"""Motor-CAD conversion rule: layers of the winding."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan._core.check import needed

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex,
    machine: Machine,
    other_dict: dict,
    other_unit_dict: dict | None = None,
) -> Machine:
    """Conversion of winding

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
    unit_dict = needed(other_unit_dict, "other_unit_dict")
    rule.unit_type = ""
    other_path_list = ["[Winding_Design]", "Winding_Type"]
    Nlayer = rule.get_other(other_dict, other_path_list, unit_dict)

    rule.unit_type = ""
    other_path_list = ["[Magnetics]", "MagPathType"]
    type = rule.get_other(other_dict, other_path_list, unit_dict)

    if Nlayer == "Overlapping":
        machine.stator.winding.Nlayer = 2
        if type == 2:
            machine.stator.winding.is_change_layer = True
        else:
            machine.stator.winding.is_change_layer = False

    else:
        machine.stator.winding.Nlayer = 1
    return machine


def P_to_other(
    rule: RuleComplex,
    machine: Machine,
    other_dict: dict,
    other_unit_dict: dict | None = None,
) -> dict:
    """conversion obj machine in dict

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

    return other_dict  # Not written: the number of layers is not converted
