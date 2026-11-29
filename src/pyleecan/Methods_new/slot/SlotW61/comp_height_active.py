import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def comp_height_active(self, lam: Lamination | Notch | None = None) -> float:
    """Compute the height of the winding area

    Parameters
    ----------
    self : SlotW61
        A SlotW61 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    Hwind: float
        Height of the winding area [m]

    """

    point_dict = self._comp_point_coordinate(lam=lam)
    Z4 = point_dict["Z4"]
    Z5 = point_dict["Z5"]

    # Compute the point in the tooth ref
    hsp = np.pi / self.Zs
    Z4t = Z4 * np.exp(1j * hsp)
    Z5t = Z5 * np.exp(1j * hsp)
    Zw4t = Z4t - self.H3 + 1j * ((self.W1 - self.W2) / 2 - self.W3)
    Zw2t = Z5t + self.H4

    return abs(Zw4t) - abs(Zw2t)
