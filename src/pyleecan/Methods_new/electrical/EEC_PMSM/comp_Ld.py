from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_Ld(self, machine: Machine | None = None) -> None:
    """Compute and set the stator winding inductance along d-axis for the EEC

    Parameters
    ----------
    self : EEC_PMSM
        an EEC_PMSM object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    Id = self.OP.get_Id_Iq()["Id"]
    if Id not in [None, 0]:
        if self.Phid is None:
            self.comp_Phidq(machine=machine)
        if self.Phid_mag is None:
            self.comp_Phidq_mag(machine=machine)
        self.Ld = (self.Phid - self.Phid_mag) / Id
    else:
        self.Ld = None
