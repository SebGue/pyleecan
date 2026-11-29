import numpy as np
from ....Classes_pydantic.machine.lamination import Lamination


def comp_volumes(self) -> dict:
    """Compute the Lamination volumes

    Parameters
    ----------
    self : LamH
        A LamH object

    Returns
    -------
    V_dict: dict
        Lamination volume dictionary (Vlam, Vvent, Vmag, Vhole) [m**3]

    """

    V_dict = Lamination.comp_volumes(self)
    Lt = self.comp_length()

    Vhole = 0
    Vmag = 0
    for hole in self.get_hole_list():
        Vhole += hole.Zh * hole.comp_surface(lam=self) * Lt
        if hole.has_magnet():
            Vmag += hole.Zh * hole.comp_volume_magnets(lam=self)

    V_dict["Vmag"] = Vmag
    V_dict["Vhole"] = Vhole

    return V_dict
