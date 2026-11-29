from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_parameters(self, machine: Machine | None = None) -> None:
    """Compute and set the parameter attributes of the EEC that are not set:
    resistance, skin effect factors, inductance, fluxlinkage and back emf

    Parameters
    ----------
    self : EEC_PMSM
        an EEC_PMSM object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    # Check that OP and temperature are set
    assert self.OP is not None
    assert self.Tsta is not None

    if self.type_skin_effect:
        # Update skin effect
        self.comp_skin_effect(machine=machine)

    # Compute stator winding resistance
    if self.R1 is None:
        self.comp_R1(machine=machine)

    # Compute stator winding flux in open-circuit
    if self.Phid_mag is None or self.Phiq_mag is None:
        self.comp_Phidq_mag(machine=machine)

    # Compute stator winding flux
    if self.Phid is None or self.Phiq is None:
        self.comp_Phidq(machine=machine)

    # Compute stator winding inductance along d-axis
    if self.Ld is None:
        self.comp_Ld(machine=machine)

    # Compute stator winding inductance along q-axis
    if self.Lq is None:
        self.comp_Lq(machine=machine)
