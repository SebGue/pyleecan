from ....classes_common.parents import container_or_parent
from ....classes_common.logger_context import get_logger
import numpy as np

from ....Classes_pydantic.electrical.eec_scim import EEC_SCIM
from ....Classes_pydantic.electrical.eec_pmsm import EEC_PMSM
from ....Classes_pydantic.machine.machine_scim import MachineSCIM
from ....Classes_pydantic.machine.machine_sipmsm import MachineSIPMSM
from ....Classes_pydantic.machine.machine_ipmsm import MachineIPMSM

from ...simulation.Input import InputError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.output.output import Output


def run(self, output: Output | None = None) -> None:
    """Run the Electrical module

    Parameters
    ----------
    output : Output, optional
        Output of the simulation (default: the parent of the simulation)
    """
    output = container_or_parent(self, output, "output", depth=2)
    if output is None and container_or_parent(self, None, "simu") is None:
        raise InputError("The Electrical object must be in a Simulation object to run")
    if output is None:
        raise InputError("The Simulation object must be in an Output object to run")

    get_logger(self).info("Starting Electric module")

    machine = output.simu.machine

    if self.eec is None:
        # Init EEC depending on machine type
        if isinstance(machine, MachineSCIM):
            self.eec = EEC_SCIM()
        elif isinstance(machine, (MachineSIPMSM, MachineIPMSM)):
            self.eec = EEC_PMSM()
    else:
        # Check that EEC is consistent with machine type
        if isinstance(machine, MachineSCIM) and not isinstance(self.eec, EEC_SCIM):
            raise Exception(
                "Cannot run Electrical model if machine is SCIM and eec is not EEC_SCIM"
            )
        elif isinstance(machine, (MachineSIPMSM, MachineIPMSM)) and not isinstance(
            self.eec, EEC_PMSM
        ):
            raise Exception(
                "Cannot run Electrical model if machine is PMSM and eec is not EEC_PMSM"
            )

    # Initialize all the parameters of the EEC
    eec_out = self.eec.copy()  # Keep reference
    output.elec.eec = eec_out  # For parent setup
    # EEC will be computed on:
    eec_out.Tsta = self.Tsta
    eec_out.Trot = self.Trot
    eec_out.OP = output.elec.OP

    # LUT should contains a full EEC at given OP/T
    if self.LUT_enforced is not None:
        eec_out.clear_parameters()  # Remove eec enforced parameters to use LUT ones
        eec_out.type_skin_effect = self.LUT_enforced.simu.elec.eec.type_skin_effect
        eec_out.update_from_ref(self.LUT_enforced, machine=machine)
    else:
        # Compute/Enforce parameters of the electrical equivalent circuit
        eec_out.comp_parameters(machine=machine)

    if output.elec.PWM is None:
        # Solve the electrical equivalent circuit for fundamental only
        out_dict = eec_out.solve()
    else:
        # Generate voltage signal (PWM signal generation is the only strategy for now)
        if output.elec.PWM.U0 is None:
            # Current driven mode
            # Solve the electrical equivalent circuit for fundamental current
            # to get fundamental phase voltage
            out_dict = eec_out.solve()
            U0c = out_dict["Ud"] + 1j * out_dict["Uq"]
            output.elec.PWM.U0 = abs(U0c)
            output.elec.PWM.Phi0 = np.angle(U0c)

            # Calculate PWM voltage
            self.gen_drive(output)

        else:
            # Voltage driven mode
            # Calculate PWM voltage first
            self.gen_drive(output)

            # Solve the electrical equivalent circuit for fundamental voltage
            # to get fundamental current
            out_dict = eec_out.solve()

        # Solve for each voltage harmonics in case of PWM
        out_dict["Is_PWM"] = eec_out.solve_PWM(
            output,
            is_skin_effect_inductance=self.is_skin_effect_inductance
            and self.type_skin_effect != 0,
        )

    # Compute losses due to Joule effects
    out_dict = eec_out.comp_joule_losses(out_dict, machine)

    # Compute electromagnetic power
    out_dict = self.comp_power(out_dict, machine)

    # Compute torque
    self.comp_torque(out_dict, output.elec.OP.get_N0())

    # Store electrical quantities contained in out_dict in OutElec, as Data object if necessary
    output.elec.store(out_dict, output=output)
