"""Motor-CAD conversion rule: length of the end windings."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex, machine: Machine, other_dict: dict, other_unit_dict: dict
) -> Machine:
    """Converts the MLT motor-cad slot into pyleecan lewout.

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
    other_path_list = ["[Winding_Design]", "EWdg_MLT"]
    MLT = rule.get_other(other_dict, other_path_list, other_unit_dict)

    if machine.stator.winding.end_winding is None:
        cp = 0
    else:
        cp = machine.stator.winding.end_winding.comp_length(
            winding=machine.stator.winding, lam=machine.stator
        )

    lewout = 1 / 2 * (MLT / 2 - machine.stator.comp_length()) - cp

    machine.stator.winding.Lewout = lewout / 1000  # convertion mm to m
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
