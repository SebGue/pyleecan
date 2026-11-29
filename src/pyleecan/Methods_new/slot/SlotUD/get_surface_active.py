from ....classes_common.parents import container_or_parent
from ....Functions_pydantic.utils.labels import WIND_LAB
from ....Classes_pydantic.geometry.segment import Segment
from ....Classes_pydantic.geometry.arc1 import Arc1
from ....Classes_pydantic.geometry.surf_line import SurfLine
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch
    from ....Classes_pydantic.geometry.surface import Surface


def get_surface_active(self, alpha: float = 0, delta: complex = 0, lam: Lamination | Notch | None = None, lam_label: str | None = None) -> Surface:
    """Return the full winding surface

    Parameters
    ----------
    self : SlotUD
        A SlotUD object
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
    # get curve_list
    type_line_wind = self.type_line_wind
    if self.wind_begin_index is None and self.wind_end_index is None:
        # Winding not define, use complete surface
        line_list = self.build_geometry(lam=lam)
        type_line_wind = 1  # Enforce Arc1
    else:
        line_list = self.build_geometry(lam=lam)[self.wind_begin_index : self.wind_end_index]

    # Add closing line
    if type_line_wind == 0:
        line_list.append(
            Segment(begin=line_list[-1].get_end(), end=line_list[0].get_begin())
        )
    else:
        line_list.append(
            Arc1(
                begin=line_list[-1].get_end(),
                end=line_list[0].get_begin(),
                radius=-abs(line_list[-1].get_end()),
                is_trigo_direction=False,
            )
        )

    if lam_label is None:
        lam_label = lam.get_label()
    label = lam_label + "_" + WIND_LAB + "_R0-T0-S0"
    surface = SurfLine(line_list=line_list, label=label)
    surface.comp_point_ref(is_set=True)

    # Apply transformation
    surface.rotate(alpha)
    surface.translate(delta)

    return surface
