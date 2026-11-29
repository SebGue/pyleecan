import numpy as np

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
    self : SlotM18_2
        A SlotM18_2 object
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
    ZM2 = point_dict["ZM3"]
    ZM3 = point_dict["ZM4"]
    ZM4 = point_dict["ZM6"]

    curve_list: list[Line] = list()
    curve_list.append(Segment(begin=ZM1, end=ZM2))

    if self.is_outwards(lam=lam):
        curve_list.append(
            Arc1(
                begin=ZM2,
                end=ZM3,
                radius=(Rbo - self.H0_bore - self.H0_gap),
                is_trigo_direction=True,
            )
        )
    else:
        curve_list.append(
            Arc1(
                begin=ZM2,
                end=ZM3,
                radius=(Rbo + self.H0_bore + self.H0_gap),
                is_trigo_direction=True,
            )
        )

    curve_list.append(Segment(begin=ZM3, end=ZM4))

    if self.is_outwards(lam=lam):
        curve_list.append(Arc1(begin=ZM4, end=ZM1, radius=-Rbo, is_trigo_direction=False))
    else:
        curve_list.append(Arc1(begin=ZM4, end=ZM1, radius=-Rbo, is_trigo_direction=False))

    Zmid = (abs(ZM1) + abs(ZM3)) / 2

    surface = SurfLine(
        line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
    )

    # Apply transformation
    surface.rotate(alpha)
    surface.translate(delta)

    # init prop_dict
    for line in surface.line_list:
        line.prop_dict = dict()

    return surface
