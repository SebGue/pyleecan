from __future__ import annotations

from typing import TYPE_CHECKING
from warnings import warn

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.machine.lam_slot_wind import LamSlotWind
    from pyleecan.Classes_pydantic.simulation.op_dq import OPdq


def comp_loss_joule(
    lam: LamSlotWind, T_op: float, OP: OPdq, type_skin_effect: int
) -> float:
    """Calculate joule losses in given lamination and OP

    Parameters
    ----------
    lam: LamSlotWind
        a lamination object with windings
    T_op: float
        Winding temperature in degree Celsius
    OP: OP
        An Op object
    type_skin_effect: int
        1 to include skin effect, 0 to ignore it

    Returns
    -------
    Pjoule : float
        Joule losses [W]
    """

    warn(
        "comp_loss_joule is deprecated, it is not used by pyleecan (removed in Phase 2)",
        DeprecationWarning,
        stacklevel=2,
    )
    Rs = lam.comp_resistance_wind(T=T_op)
    qs = lam.winding.qs

    if type_skin_effect > 0:
        # Account for skin effect
        kr_skin = lam.winding.conductor.comp_skin_effect_resistance(
            T_op=T_op, freq=OP.get_felec(), winding=lam.winding, lam=lam
        )
        Rs *= kr_skin

    # Calculate overall joule losses
    Pjoule = qs * Rs * (OP.Id_ref**2 + OP.Iq_ref**2)

    return Pjoule
