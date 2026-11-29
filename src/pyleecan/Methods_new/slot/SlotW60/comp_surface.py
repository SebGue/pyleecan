import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def comp_surface(self, lam: Lamination | Notch | None = None) -> float:
    """Compute the Slot total surface (by analytical computation).
    Caution, the bottom of the Slot is an Arc

    Parameters
    ----------
    self : SlotW60
        A SlotW60 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    S: float
        Slot total surface [m**2]

    """

    point_dict = self._comp_point_coordinate(lam=lam)
    Z5 = point_dict["Z5"]
    Z6 = point_dict["Z6"]
    Z7 = point_dict["Z7"]

    Rext = self.get_Rbo(lam=lam)
    Rint = abs(Z5)

    # Surface of a slot pitch
    Sring = (np.pi * Rext**2 - np.pi * Rint**2) * 1 / self.Zs

    # Surface of the isocele triangle Z5 Z6 Z7
    D75 = abs(Z7 - Z5)
    Zmid = (Z5 + Z7) / 2
    H = abs(Z6 - Zmid)
    Stri = H * D75 / 2

    # Tooth surface
    St = self.H1 * self.W1 + self.H2 * self.W2

    alpha_top = 2 * np.arcsin(self.W1 / (2 * self.R1))
    Sarc_top = (self.R1**2.0) / 2.0 * (alpha_top - np.sin(alpha_top))

    alpha_bot1 = 2 * np.arcsin(self.W2 / (2 * Rint))
    Sarc_bot1 = (Rint**2.0) / 2.0 * (alpha_bot1 - np.sin(alpha_bot1))

    alpha_bot2 = 2 * np.arcsin(D75 / (2 * Rint))
    Sarc_bot2 = (Rint**2.0) / 2.0 * (alpha_bot2 - np.sin(alpha_bot2))

    return Sring - (St + Sarc_top + Stri - Sarc_bot1 - Sarc_bot2)
