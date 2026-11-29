from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_Lq(self, machine: Machine | None = None) -> None:
    """Compute and set the stator winding inductance along q-axis for the EEC

    Parameters
    ----------
    self : EEC_PMSM
        an EEC_PMSM object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    Iq = self.OP.get_Id_Iq()["Iq"]
    if Iq not in [None, 0]:
        if self.Phiq is None:
            self.comp_Phidq(machine=machine)
        if self.Phiq_mag is None:
            self.comp_Phidq_mag(machine=machine)
        self.Lq = (self.Phiq - self.Phiq_mag) / Iq
    else:
        self.Lq = None
