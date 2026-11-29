import numpy as np
from ....Functions_pydantic.utils.geometry import circle_from_3_points
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
    """Compute the point coordinates needed to plot the Slot.

    Parameters
    ----------
    self : SlotCirc
        A SlotCirc object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    point_dict: dict
        A dict of the slot coordinates
    """

    if self.is_H0_bore is None:
        self.is_H0_bore = True  # Set default value
    Rbo = self.get_Rbo(lam=lam)
    alpha = self.comp_angle_opening(lam=lam)

    Z1 = Rbo * np.exp(-1j * alpha / 2)
    Z2 = Rbo * np.exp(1j * alpha / 2)
    if self.is_H0_bore:
        if self.is_outwards(lam=lam):
            ZM = Rbo + self.H0
        else:
            ZM = Rbo - self.H0
        R0, _ = circle_from_3_points(Z1, Z2, ZM)
        ZH = Rbo
    else:
        if self.is_outwards(lam=lam):
            ZM = (Z1 + Z2) / 2 + self.H0
        else:
            ZM = (Z1 + Z2) / 2 - self.H0
        ZH = (Z1 + Z2) / 2
        R0 = None

    point_dict = dict()
    # symetry
    point_dict["Z1"] = Z1
    point_dict["Z2"] = Z2
    point_dict["ZM"] = ZM
    point_dict["ZH"] = ZH  # For H0 schematics
    # Store R0 for _comp_R0
    if R0 is not None:
        point_dict["R0"] = R0
    return point_dict
