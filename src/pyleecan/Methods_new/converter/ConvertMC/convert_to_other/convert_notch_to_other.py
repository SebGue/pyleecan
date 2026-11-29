from .....classes_common.logger_context import get_logger
from .....Classes_pydantic.slot.slot_m19 import SlotM19


def convert_notch_to_other(self, is_stator: bool) -> None:
    """selection step to add rules for notch

    Parameters
    ----------
    self : ConvertMC
        A ConvertMC object
    is_stator : bool
        True slot is in stator, False slot is in rotor
    """

    if is_stator:
        len_nocth = len(self.machine.stator.notch)
    else:
        len_nocth = len(self.machine.rotor.notch)

    # If there is any notch, then do nothing
    if len_nocth == 0:
        return

    if not is_stator:
        # A MC machine has the possibility to have a single notch set
        if len_nocth > 1:
            get_logger(self).info("A Motor-cad machine can only have one notch set")
            get_logger(self).info("Only the first notch set will be added")

        if isinstance(self.machine.rotor.notch[0].notch_shape, SlotM19):
            self.add_rule_notch(is_stator)
            get_logger(self).warning(
                "Approximation: top of slot is flat in Pyleecan contrary to MC top is rounded"
            )

        else:
            get_logger(self).error("Only the slotM19 can be converted")

    else:
        get_logger(self).error("Motor-CAD machine can't have stator notch")
