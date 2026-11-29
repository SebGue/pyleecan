import numpy as np
from ....Functions_pydantic.utils.geometry import inter_line_line
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
    """Compute the point coordinate needed to plot the Slot.

    Parameters
    ----------
    self : SlotW63
        A SlotW63 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    point_dict: dict
        A dict of the slot point coordinates

    """

    Rbo = self.get_Rbo(lam=lam)
    hsp = np.pi / self.Zs  # Half slot pitch

    alpha = np.arcsin(self.W1 / (2 * Rbo))

    # Point used to define geometry of slot
    Z1 = Rbo * np.exp(1j * alpha)
    Z2 = Z1 - self.H2
    Z3 = Z2 - ((self.W1 - self.W0) / 2) * np.sin(self.H1) - 1j * ((self.W1 - self.W0) / 2)
    Z4 = Z3 - self.H0

    # Set points in correct base with a rotation
    Z1 = Z1 * np.exp(-1j * hsp)
    Z2 = Z2 * np.exp(-1j * hsp)
    Z3 = Z3 * np.exp(-1j * hsp)
    Z4 = Z4 * np.exp(-1j * hsp)

    Z5 = Z4.conjugate()
    Z6 = Z3.conjugate()
    Z7 = Z2.conjugate()
    Z8 = Z1.conjugate()

    Zmid = (Z2 + Z7) / 2

    # Zw are points used to define geometry of winding
    Zw1 = Zmid - 1j * self.W2 / 2
    Zc = Zw1 - 1
    Zw2 = inter_line_line(Z5, Z4, Zw1, Zc)
    Zw2 = Zw2[0]

    Zw1s = Zw1.conjugate()
    Zw2s = Zw2.conjugate()

    point_dict = dict()
    # symetry
    point_dict["Z1"] = Z1
    point_dict["Z2"] = Z2
    point_dict["Z3"] = Z3
    point_dict["Z4"] = Z4
    point_dict["Z5"] = Z5
    point_dict["Z6"] = Z6
    point_dict["Z7"] = Z7
    point_dict["Z8"] = Z8

    point_dict["Zw1"] = Zw1
    point_dict["Zw2"] = Zw2
    point_dict["Zw1s"] = Zw1s
    point_dict["Zw2s"] = Zw2s

    return point_dict
