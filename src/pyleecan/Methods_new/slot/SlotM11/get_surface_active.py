from ....Classes_pydantic.geometry.arc1 import Arc1
from ....Classes_pydantic.geometry.segment import Segment
from ....Classes_pydantic.geometry.surf_line import SurfLine
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.geometry.line import Line
    from ....Classes_pydantic.machine.notch import Notch
    from ....Classes_pydantic.geometry.surface import Surface


def get_surface_active(self, alpha: float = 0, delta: complex = 0, lam: Lamination | Notch | None = None, lam_label: str | None = None) -> Surface:
    """Return the full active surface

    Parameters
    ----------
    self : SlotM11
        A SlotM11 object
    alpha : float
        float number for rotation (Default value = 0) [rad]
    delta : complex
        complex number for translation (Default value = 0)
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)
    lam_label : str, optional
        Label of the lamination (default: lam.get_label(), which reads
        the machine holding the lamination)

    Returns
    -------
    surf_act: Surface
        Surface corresponding to the Active Area
    """

    # get the name of the lamination
    st = self.get_name_lam(lam=lam, lam_label=lam_label)
    Rbo = self.get_Rbo(lam=lam)

    point_dict = self._comp_point_coordinate(lam=lam)
    ZM1 = point_dict["ZM1"]
    ZM2 = point_dict["ZM2"]
    ZM3 = point_dict["ZM3"]
    ZM4 = point_dict["ZM4"]
    Z1 = point_dict["Z1"]
    Z4 = point_dict["Z4"]

    curve_list: list[Line] = list()
    # Case Z2-Z1 overlapping with ZM1-ZM2
    if self.H0 != 0 and self.H0 < self.H1 and self.W0 == self.W1:
        curve_list.append(Segment(begin=ZM1, end=Z1))
        curve_list.append(Segment(begin=Z1, end=ZM2))
    else:
        curve_list.append(Segment(begin=ZM1, end=ZM2))

    if self.is_outwards(lam=lam):
        curve_list.append(
            Arc1(begin=ZM2, end=ZM3, radius=(Rbo + self.H0 - self.H1), is_trigo_direction=True)
        )
    else:
        curve_list.append(
            Arc1(begin=ZM2, end=ZM3, radius=(Rbo - self.H0 + self.H1), is_trigo_direction=True)
        )

    # Case Z3-Z4 overlapping with ZM3-ZM4
    if self.H0 != 0 and self.H0 < self.H1 and self.W0 == self.W1:
        curve_list.append(Segment(begin=ZM3, end=Z4))
        curve_list.append(Segment(begin=Z4, end=ZM4))
    else:
        curve_list.append(Segment(begin=ZM3, end=ZM4))

    if self.is_outwards(lam=lam):
        curve_list.append(Arc1(begin=ZM4, end=ZM1, radius=-Rbo - self.H0, is_trigo_direction=False))
    else:
        curve_list.append(Arc1(begin=ZM4, end=ZM1, radius=-Rbo + self.H0, is_trigo_direction=False))

    Zmid = (abs(ZM1) + abs(ZM3)) / 2

    surface = SurfLine(
        line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
    )

    # Apply transformation
    surface.rotate(alpha)
    surface.translate(delta)

    return surface
