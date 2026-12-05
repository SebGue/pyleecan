"""Motor-CAD conversion rule: H1 of the SlotW11 of the rotor."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.machine.machine import Machine


def other_to_P(
    rule: RuleComplex,
    machine: Machine,
    other_dict: dict,
    other_unit_dict: dict | None = None,
):
    """Conversion H1 in m to slotW11.

    Parameters
    ----------
    rule : RuleComplex
        The complex conversion rule
    machine : Machine
        A obj machine
    other_dict : dict
        A dict with the conversion obj machine
    other_unit_dict : dict
        dict with unit to make conversion (key: unit family, value: factor)

    Return
    ---------
    machine : Machine
        A obj machine
    """
    # H1 has already been defined in [rad] with a RuleSimple
    from typing import cast

    from pyleecan.slot.slot_w11 import SlotW11

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    slot = cast(SlotW11, machine.rotor.slot)
    H1 = slot.get_H1(lam=machine.rotor)
    slot.H1_is_rad = False
    slot.H1 = H1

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
