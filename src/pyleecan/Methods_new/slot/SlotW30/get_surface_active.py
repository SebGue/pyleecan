from ....classes_common.parents import container_or_parent
from ....Functions_pydantic.utils.labels import WIND_LAB, DRAW_PROP_LAB
from ....Classes_pydantic.geometry.surf_line import SurfLine
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.geometry.line import Line
    from ....Classes_pydantic.machine.notch import Notch
    from ....Classes_pydantic.geometry.surface import Surface


def get_surface_active(self, alpha: float = 0, delta: complex = 0, lam: Lamination | Notch | None = None, lam_label: str | None = None) -> Surface:
    """Return the full winding surface

    Parameters
    ----------
    self : SlotW15
        A SlotW15 object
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
    surf_wind: Surface
        Surface corresponding to the Winding Area
    """
    lam = container_or_parent(self, lam, "lam")

    # Create curve list
    line_dict = self._comp_line_dict(lam=lam)
    if self.R1 != 0 and self.R2 != 0:
        curve_list: list[Line] = [
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-8"],
            line_dict["8-9"],
            line_dict["9-10"],
            line_dict["10-11"],
            line_dict["11-2"],
        ]

    elif self.R1 == 0 and self.R2 != 0:
        curve_list: list[Line] = [
            line_dict["2-40"],
            line_dict["40-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-8"],
            line_dict["8-100"],
            line_dict["100-11"],
            line_dict["11-2"],
        ]

    elif self.R1 != 0 and self.R2 == 0:
        curve_list: list[Line] = [
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-60"],
            line_dict["60-80"],
            line_dict["80-9"],
            line_dict["9-10"],
            line_dict["10-11"],
            line_dict["11-2"],
        ]

    elif self.R1 == 0 and self.R2 == 0:
        curve_list: list[Line] = [
            line_dict["2-40"],
            line_dict["40-60"],
            line_dict["60-80"],
            line_dict["80-100"],
            line_dict["100-11"],
            line_dict["11-2"],
        ]

    curve_list = [line for line in curve_list if line is not None]

    # Only the closing arc (12-2) needs to be drawn (in FEMM)
    for curve in curve_list[:-1]:
        if curve.prop_dict is None:
            curve.prop_dict = dict()
        curve.prop_dict.update({DRAW_PROP_LAB: False})

    # Creating surface
    if lam_label is None:
        lam_label = lam.get_label()
    label = lam_label + "_" + WIND_LAB + "_R0-T0-S0"
    if self.is_outwards(lam=lam):
        Zmid = self.get_Rbo(lam=lam) + self.H0 + self.H1 / 2
    else:
        Zmid = self.get_Rbo(lam=lam) - self.H0 - self.H1 / 2
    surface = SurfLine(line_list=curve_list, label=label, point_ref=Zmid)

    # Apply transformation
    surface.rotate(alpha)
    surface.translate(delta)

    return surface
