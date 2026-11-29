import numpy as np
from ....Classes_pydantic.geometry.arc1 import Arc1
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def comp_height(self, lam: Lamination | Notch | None = None) -> float:
    """Compute the height of the Slot.
    Caution, the bottom of the Slot is an Arc

    Parameters
    ----------
    self : SlotW11
        A SlotW11 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    Htot: float
        Height of the slot [m]

    """
    if self.is_cstt_tooth and (self.W1 is None or self.W2 is None):
        # Compute W1 and W2 to match W3 tooth constraint
        self._comp_W(lam=lam)

    Rbo = self.get_Rbo(lam=lam)

    if self.is_outwards(lam=lam):
        if self.R1 * 2 == self.W2:
            # Computation of the arc height
            alpha = self.comp_angle_opening(lam=lam) / 2
            Harc = float(Rbo * (1 - np.cos(alpha)))
            return self.H0 + self.get_H1(lam=lam) + self.H2 - Harc

        else:
            line_dict = self._comp_line_dict(lam=lam)
            Arc = line_dict["6-7"]
            Ndisc = 200
            point_list = Arc.discretize(Ndisc)
            point_list = np.array(point_list)
            return max(abs(point_list)) - Rbo

    else:
        # Computation of the arc height
        alpha = self.comp_angle_opening(lam=lam) / 2
        Harc = float(Rbo * (1 - np.cos(alpha)))
        return self.H0 + self.get_H1(lam=lam) + self.H2 + Harc
