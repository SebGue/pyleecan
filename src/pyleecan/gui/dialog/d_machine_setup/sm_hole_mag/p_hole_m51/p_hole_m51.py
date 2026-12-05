from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_ALPHA,
    OUT_MAGNET,
    OUT_SURFACE,
    MagnetsPage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m51.ui_p_hole_m51 import (
    Ui_PHoleM51,
)
from pyleecan.slot.hole_m51 import HoleM51


class PHoleM51(Ui_PHoleM51, MagnetsPage):
    """Page to set the Hole Type 51."""

    # Information for WHoleMag
    hole_name = "Hole Type 51"
    """Name of the hole in the combobox"""
    hole_type = HoleM51
    """Hole class of the page"""
    fields = ("W0", "W1", "W2", "W3", "W4", "W5", "W6", "W7", "H0", "H1", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    magnet_fields = ("W2", "W3", "W4", "W5", "W6", "W7")
    """Widths of the magnets (fields of the page)"""
    mats: ClassVar[dict[str, str]] = {
        "w_mat_0": "mat_void",
        "w_mat_1": "magnet_0",
        "w_mat_2": "magnet_1",
        "w_mat_3": "magnet_2",
    }
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
        OUT_ALPHA,
        (
            "out_Whole",
            "Wslot",
            "m",
            lambda hole, lam: hole.comp_width(lam=lam),
        ),
    )
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
    empty_image = "HoleM51_empty_int_rotor"
    """Schematics of the hole without magnet"""
