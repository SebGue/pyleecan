import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def comp_surface_active(self, lam: Lamination | Notch | None = None) -> float:
    """Compute the Slot inner active surface (by analytical computation)

    Parameters
    ----------
    self : SlotM14
        A SlotM14 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    Swind: float
        Slot inner active surface [m**2]

    """

    point_dict = self._comp_point_coordinate(lam=lam)
    ZM1 = point_dict["ZM1"]
    ZM2 = point_dict["ZM2"]

    R1 = abs(ZM1)
    R2 = abs(ZM2)

    S1 = np.pi * R1**2 * (self.W1 / (2 * np.pi))
    S2 = np.pi * R2**2 * (self.W1 / (2 * np.pi))

    # Arc (Zm1,0,Zm2)
    alpha = -2 * np.angle(ZM2)
    Sarc1 = (R2**2.0) / 2.0 * (alpha - np.sin(alpha))

    # Arc (ZM1, Zc, ZM2)
    alpha = 2 * float(np.arcsin(-ZM2.imag / self.Rtopm))
    Sarc2 = (self.Rtopm**2.0) / 2.0 * (alpha - np.sin(alpha))

    return abs(S1 - S2) - Sarc1 + Sarc2
