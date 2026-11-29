from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_Phidq_mag(self, machine: Machine | None = None) -> None:
    """Compute and set the stator winding flux in open-circuit for the EEC

    Parameters
    ----------
    self : EEC_PMSM
        an EEC_PMSM object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """
    OP_oc = self.OP.copy()
    OP_oc.Id_ref = 0
    OP_oc.Iq_ref = 0

    Phi_dqh_mag_mean = self.comp_fluxlinkage(OP=OP_oc, machine=machine)[0]

    self.Phid_mag = float(Phi_dqh_mag_mean[0])
    self.Phiq_mag = float(Phi_dqh_mag_mean[1])
