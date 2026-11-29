import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
    """Compute the average opening angle of the Slot

    Parameters
    ----------
    self : SlotW61
        A SlotW61 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    alpha: float
        Average opening angle of the slot [rad]

    """

    slot_pitch = 2 * np.pi / self.Zs
    tooth_angle = float(2 * np.arcsin(self.W0 / (2 * self.get_Rbo(lam=lam))))

    return slot_pitch - tooth_angle
