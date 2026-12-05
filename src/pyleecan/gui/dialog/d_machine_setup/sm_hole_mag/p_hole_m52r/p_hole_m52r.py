from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_ALPHA,
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m52r.ui_p_hole_m52r import (
    Ui_PHoleM52R,
)
from pyleecan.slot.hole_m52r import HoleM52R


class PHoleM52R(Ui_PHoleM52R, HolePage):
    """Page to set the Hole Type 52R."""

    # Information for WHoleMag
    hole_name = "Hole Type 52R"
    """Name of the hole in the combobox"""
    hole_type = HoleM52R
    """Hole class of the page"""
    fields = ("W0", "W1", "H0", "H1", "H2", "R0")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    mats: ClassVar[dict[str, str]] = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0"}
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
        OUT_ALPHA,
    )
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
    empty_image = "HoleM52R_empty_int_rotor"
    """Schematics of the hole without magnet"""
