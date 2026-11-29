from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def build_geometry_active(self, Nrad: int, Ntan: int, is_simplified: bool = False, alpha: float = 0, delta: complex = 0, lam: Lamination | Notch | None = None, lam_label: str | None = None):
    """Split the slot active area in several zone
    This method assume that the active area is centered on X axis and symetrical
    Otherwise a dedicated build_geometry_active method must be provided

    Parameters
    ----------
    self : SlotUD2
        A SlotUD2 object
    Nrad : int
        Number of radial layer
    Ntan : int
        Number of tangentiel layer
    is_simplified : bool
        boolean to specify if coincident lines are considered as one or different lines (Default value = False)
    alpha : float
        Angle for rotation (Default value = 0) [rad]
    delta : Complex
        complex for translation (Default value = 0)
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)
    lam_label : str, optional
        Label of the lamination (default: lam.get_label(), which reads
        the machine holding the lamination)

    Returns
    -------
    surf_list:
        List of surface delimiting the active zone
    """

    # Local import: avoids circular imports
    from ....Classes_pydantic.slot.slot import Slot


    key = "Nrad=" + str(Nrad) + ", Ntan=" + str(Ntan)

    if self.split_active_surf_dict is not None and key in self.split_active_surf_dict:
        surf_list = [surf.copy() for surf in self.split_active_surf_dict[key]]
        self.set_label(surf_list, Nrad, Ntan, self.get_name_lam(lam=lam, lam_label=lam_label))
        return surf_list
    else:
        return Slot.build_geometry_active(
            self,
            Nrad=Nrad,
            Ntan=Ntan,
            alpha=alpha,
            delta=delta,
            lam=lam, lam_label=lam_label,
        )
