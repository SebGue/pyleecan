import numpy as np

from ....Classes_pydantic.geometry.segment import Segment
from ....Classes_pydantic.geometry.arc1 import Arc1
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
    self : SlotM15
        A SlotM15 object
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

    point_dict = self._comp_point_coordinate(lam=lam)
    ZM0 = point_dict["ZM0"]
    ZM1 = point_dict["ZM1"]
    ZM2 = point_dict["ZM2"]
    ZM3 = point_dict["ZM3"]
    ZM4 = point_dict["ZM4"]

    curve_list: list[Line] = list()
    curve_list.append(Segment(begin=ZM1, end=ZM2))
    if self.is_outwards(lam=lam):
        curve_list.append(Arc1(begin=ZM2, end=ZM3, radius=-self.Rtopm, is_trigo_direction=False))
    else:
        curve_list.append(Arc1(begin=ZM2, end=ZM3, radius=self.Rtopm))
    curve_list.append(Segment(begin=ZM3, end=ZM4))
    curve_list.append(Arc1(begin=ZM4, end=ZM1, radius=-abs(ZM4), is_trigo_direction=False))

    Zmid = (abs(ZM1) + abs(ZM3)) / 2  # ref. point on x-axis with respective radius

    surface = SurfLine(
        line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
    )

    # Apply transformation
    surface.rotate(alpha)
    surface.translate(delta)

    return surface
