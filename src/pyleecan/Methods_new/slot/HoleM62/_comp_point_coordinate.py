import numpy as np
from ....Functions_pydantic.utils.geometry import inter_line_circle
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination


def _comp_point_coordinate(self, lam: Lamination | None = None) -> dict:
    """Compute the point coordinates needed to plot the Slot.

    Parameters
    ----------
    self : HoleM62
        A HoleM62 object
    lam : Lamination, optional
        Lamination holding the hole (default: the parent)

    Returns
    -------
    point_dict: dict
        A dict of the slot coordinates
    """

    Rbo = self.get_Rbo(lam=lam)
    point_dict = dict()
    # comp point coordinate (in complex)
    if self.W0_is_rad:
        Z1 = (Rbo - self.H1 - self.H0) * np.exp(-1j * self.W0 / 2)
        Z2 = (Rbo - self.H1) * np.exp(-1j * self.W0 / 2)
        Z3 = (Rbo - self.H1) * np.exp(1j * self.W0 / 2)
        Z4 = (Rbo - self.H1 - self.H0) * np.exp(1j * self.W0 / 2)
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4

    else:
        Zc1 = ((Rbo - self.H1) ** 2) - ((self.W0 / 2) ** 2)
        Zc = np.sqrt(Zc1)

        Z7 = Zc + 1j * self.W0 / 2
        Z6 = Zc - 1j * self.W0 / 2
        Z8 = Z7 - self.H0
        Z5 = Z6 - self.H0
        point_dict["Z1"] = Z5
        point_dict["Z2"] = Z6
        point_dict["Z3"] = Z7
        point_dict["Z4"] = Z8

    return point_dict
