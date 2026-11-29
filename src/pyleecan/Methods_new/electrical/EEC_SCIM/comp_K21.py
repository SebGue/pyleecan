from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_K21(self, machine: Machine | None = None) -> None:
    """Compute and set winding transformation ratios

    Parameters
    ----------
    self : EEC_SCIM
        An EEC_SCIM objects
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    if machine is None:
        machine = self.get_machine_from_parent()
    Zr = machine.rotor.slot.Zs
    qs = machine.stator.winding.qs
    # change from rotor frame to stator frame
    xi = machine.stator.winding.comp_winding_factor(lam=machine.stator)
    Ntspc = machine.stator.winding.comp_Ntsp(lam=machine.stator)

    # winding transformation ratios
    K21 = (xi[0] * Ntspc) / (1 * 0.5)  # (xi1[0] * Ntspc1) / (xi2[0] * Ntspc2)  for DFIM
    # transformation ratio from secondary (2, rotor) to primary (1, stator) for impedance in SCIM case
    self.K21Z = (qs / Zr) * K21**2
    # transformation ratio from secondary (2, rotor) to primary (1, stator) for current  in SCIM case
    self.K21I = (qs / Zr) * K21
