from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m60.ui_p_hole_m60 import (
    Ui_PHoleM60,
)
from pyleecan.slot.hole_m60 import HoleM60


class PHoleM60(Ui_PHoleM60, HolePage):
    """Page to set the Hole Type 60."""

    # Information for WHoleMag
    hole_name = "Hole Type 60"
    """Name of the hole in the combobox"""
    hole_type = HoleM60
    """Hole class of the page"""
    fields = ("W0", "W1", "W2", "W3", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    mats: ClassVar[dict[str, str]] = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0", "w_mat_2": "magnet_1"}
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
    empty_image = "HoleM60_empty_int_rotor"
    """Schematics of the hole without magnet"""
