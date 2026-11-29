from __future__ import annotations

from typing import TYPE_CHECKING
from warnings import warn

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.converter.rule_complex import RuleComplex
    from pyleecan.Classes_pydantic.machine.machine import Machine


def other_to_P(
    rule: RuleComplex,
    machine: Machine,
    other_dict: dict,
    other_unit_dict: dict | None = None,
):
    """Conversion H1 in m to slotW11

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
    warn(
        "other_to_P is deprecated, it is not used by the MotorCAD conversion rules (removed in Phase 2)",
        DeprecationWarning,
        stacklevel=2,
    )
    from typing import cast

    from pyleecan.Classes_pydantic.slot.slot_w23 import SlotW23

    # Typing only: the rule also converts slots of other classes having
    # the same fields (the SlotM12 rule on a SlotM15)
    slot = cast(SlotW23, machine.stator.slot)
    H1 = slot.get_H1(lam=machine.stator)

    slot.H1 = H1
    slot.H1_is_rad = False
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
    warn(
        "P_to_other is deprecated, it is not used by the MotorCAD conversion rules (removed in Phase 2)",
        DeprecationWarning,
        stacklevel=2,
    )
    return other_dict
