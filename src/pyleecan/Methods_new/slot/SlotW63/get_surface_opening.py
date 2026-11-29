from ....classes_common.parents import container_or_parent
from ....Classes_pydantic.geometry.surf_line import SurfLine
from ....Functions_pydantic.utils.labels import SOP_LAB, DRAW_PROP_LAB
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.geometry.line import Line
    from ....Classes_pydantic.machine.notch import Notch


def get_surface_opening(self, alpha: float = 0, delta: complex = 0, lam: Lamination | Notch | None = None, lam_label: str | None = None) -> list:
    """Return the list of surfaces defining the opening area of the Slot

    Parameters
    ----------
    self : SlotW63
        A SlotW63 object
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
    surf_list : list
        list of surfaces objects
    """
    lam = container_or_parent(self, lam, "lam")

    # Create curve list
    line_dict = self._comp_line_dict(lam=lam)
    if self.W2 != 0:
        if self.H2 != 0:
            curve_list: list[Line] = [
                line_dict["1-2"],
                line_dict["2-w1"],
                line_dict["w1-w2"],
                line_dict["w2-w2s"],
                line_dict["w2s-w1s"],
                line_dict["w1s-7"],
                line_dict["7-8"],
                line_dict["8-1"],
            ]

        else:
            curve_list: list[Line] = [
                line_dict["2-w1"],
                line_dict["w1-w2"],
                line_dict["w2-w2s"],
                line_dict["w2s-w1s"],
                line_dict["w1s-7"],
                line_dict["7-2"],
            ]
    else:
        if self.H2 != 0:
            curve_list: list[Line] = [
                line_dict["1-2"],
                line_dict["2-7"],
                line_dict["7-8"],
                line_dict["8-1"],
            ]

        else:
            curve_list: list[Line] = [
                line_dict["2-7"],
                line_dict["7w-2w"],
            ]

    curve_list = [line for line in curve_list if line is not None]

    # Only the closing arc (10-1) needs to be drawn (in FEMM)
    for curve in curve_list[:-1]:
        if curve.prop_dict is None:
            curve.prop_dict = dict()
        curve.prop_dict.update({DRAW_PROP_LAB: False})

    # Create surface
    point_dict = self._comp_point_coordinate(lam=lam)
    Z2 = point_dict["Z2"]
    Z8 = point_dict["Z8"]

    Zmid = (Z8 + Z2) / 2
    if lam_label is None:
        lam_label = lam.get_label()
    label = f"{lam_label}_{SOP_LAB}_R0-T0-S0"
    surface = SurfLine(line_list=curve_list, label=label, point_ref=Zmid)

    # Apply transformation
    if alpha != 0:
        surface.rotate(alpha)
    if delta != 0:
        surface.translate(delta)

    return [surface]
