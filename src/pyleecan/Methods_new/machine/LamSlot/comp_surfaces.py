import numpy as np
from ....Classes_pydantic.machine.lamination import Lamination


def comp_surfaces(self) -> dict:
    """Compute the Lamination surfaces (Lamination, Ventilation, Slot).

    Parameters
    ----------
    self : LamSlot
        A LamSlot object

    Returns
    -------
    S_dict: dict
        Lamination surface dictionary (Slam, Svent, Sslot, Syoke, Steeth) [m**2]

    """

    S_dict = Lamination.comp_surfaces(self)
    if self.slot is None:
        Sslot = 0
    else:
        Sslot = self.get_Zs() * self.slot.comp_surface(lam=self)

    Ryoke = self.get_Ryoke()
    Hyoke = self.comp_height_yoke()
    if self.is_internal:
        S_dict["Syoke"] = np.pi * ((Ryoke + Hyoke) ** 2 - Ryoke**2) - S_dict["Svent"]
    else:
        S_dict["Syoke"] = np.pi * (Ryoke**2 - (Ryoke - Hyoke) ** 2) - S_dict["Svent"]

    S_dict["Sslot"] = Sslot
    S_dict["Slam"] -= Sslot
    S_dict["Steeth"] = S_dict["Slam"] - S_dict["Syoke"]
    return S_dict
