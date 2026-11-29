from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_R1(self, R1_ref: float | None = None, T_ref: float | None = None, machine: Machine | None = None) -> None:
    """Compute the stator phase resistance for the equivalent electrical circuit

    Parameters
    ----------
    self : EEC
        an EEC object
    R1_ref : float
        reference resistance
    T_ref : float
        reference temperature
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    if R1_ref is None:
        # Compute at correct temperature
        if machine is None:
            machine = self.get_machine_from_parent()
        R1_ref = machine.stator.comp_resistance_wind(T=self.Tsta)
    elif T_ref is None:
        # Assume that the reference match EEC temperature (should not happend)
        pass
    else:  # Adpat the temperature
        # Get stator conductor
        if machine is None:
            machine = self.get_machine_from_parent()
        CondS = machine.stator.winding.conductor

        # Compute temperature effect on stator side
        Tfact1 = CondS.comp_temperature_effect(T_op=self.Tsta, T_ref=T_ref)
        R1_ref = R1_ref * Tfact1
    # Stator resistance
    self.R1 = R1_ref * self.Xkr_skinS
