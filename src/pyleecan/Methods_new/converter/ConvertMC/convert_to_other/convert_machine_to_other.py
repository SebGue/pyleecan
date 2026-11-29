from .....classes_common.logger_context import get_logger
from .....Classes_pydantic.machine.machine_sipmsm import MachineSIPMSM
from .....Classes_pydantic.machine.machine_ipmsm import MachineIPMSM
from .....Classes_pydantic.machine.machine_scim import MachineSCIM
from .....Classes_pydantic.machine.machine_wrsm import MachineWRSM


def convert_machine_to_other(self) -> None:  # conversion to MotorCAD
    """Update other_dict with the correct machine type

    Parameters
    ----------
    self : ConvertMC
        A ConvertMC object
    """
    # check the direction of conversion
    motor_type = type(self.machine).__name__

    # selection type of machine

    if isinstance(self.machine, MachineSIPMSM):
        name_machine = "BPM"

    elif isinstance(self.machine, MachineIPMSM):
        name_machine = "BPM"

    elif isinstance(self.machine, MachineSCIM):
        name_machine = "IM"

    elif isinstance(self.machine, MachineWRSM):
        name_machine = "SYNC"

    else:
        raise NotImplementedError(
            f"Machine {motor_type} has not equivalent or has not been implementated"
        )

    get_logger(self).info(f"Conversion {motor_type} into {name_machine}")

    # writting in dict
    if "[Calc_Options]" not in self.other_dict:
        self.other_dict["[Calc_Options]"] = {"Motor_Type": name_machine}
    else:
        self.other_dict["[Calc_Options]"]["Motor_Type"] = name_machine
