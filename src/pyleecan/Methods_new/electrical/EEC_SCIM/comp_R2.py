from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_R2(self, R2_ref: float | None = None, T_ref: float | None = None, machine: Machine | None = None) -> None:
    """Compute and set the rotor phase resistance for the equivalent electrical circuit

    Parameters
    ----------
    self : EEC_SCIM
        an EEC_SCIM object
    R2_ref : float
        reference resistance
    T_ref : float
        reference temperature
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    if R2_ref is None:
        # Compute at correct temperature
        if machine is None:
            machine = self.get_machine_from_parent()
        R2_ref = machine.rotor.comp_resistance_wind(T=self.Trot)
        # putting resistance on stator side in EEC
        if self.K21Z is None:
            self.comp_K21(machine=machine)
        R2_ref = R2_ref * self.K21Z
    elif T_ref is None:
        # Assume that the reference match EEC temperature (should not happend)
        pass
    else:  # Adpat the temperature
        # Get rotor conductor
        if machine is None:
            machine = self.get_machine_from_parent()
        CondR = machine.rotor.winding.conductor

        # Compute temperature effect on stator side
        Tfact2 = CondR.comp_temperature_effect(T_op=self.Trot, T_ref=T_ref)
        R2_ref = R2_ref * Tfact2
    # Stator resistance
    self.R2 = R2_ref * self.Xkr_skinR
