from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m54.ui_p_hole_m54 import (
    Ui_PHoleM54,
)
from pyleecan.slot.hole_m54 import HoleM54


class PHoleM54(Ui_PHoleM54, HolePage):
    """Page to set the Hole Type 54."""

    # Information for WHoleMag
    hole_name = "Hole Type 54"
    """Name of the hole in the combobox"""
    hole_type = HoleM54
    """Hole class of the page"""
    fields = ("W0", "R1", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    mats: ClassVar[dict[str, str]] = {"w_mat_0": "mat_void"}
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = (OUT_SURFACE,)
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
