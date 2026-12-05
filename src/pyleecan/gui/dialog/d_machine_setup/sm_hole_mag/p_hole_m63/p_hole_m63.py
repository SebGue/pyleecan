from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m63.ui_p_hole_m63 import (
    Ui_PHoleM63,
)
from pyleecan.slot.hole_m63 import HoleM63


class PHoleM63(Ui_PHoleM63, HolePage):
    """Page to set the Hole Type 63."""

    # Information for WHoleMag
    hole_name = "Hole Type 63"
    """Name of the hole in the combobox"""
    hole_type = HoleM63
    """Hole class of the page"""
    fields = ("W0", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    mats: ClassVar[dict[str, str]] = {"w_mat_0": "magnet_0"}
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
    image = "HoleM63_mag_int_rotor"
    """Schematics (None: the one of the .ui file)"""
    empty_image = "HoleM63_empty_int_rotor"
    """Schematics of the hole without magnet"""

    def get_image(self):
        """Name of the schematics to show."""
        if self.has_magnet() and self.hole.top_flat:
            return "HoleM63_mag_int_rotor_top_flat"
        return super().get_image()

    def init_page(self):
        """Setup of the other widgets of the page."""
        super().init_page()
        self.ck_is_top_flat.setChecked(self.hole.top_flat)
        self.ck_is_top_flat.toggled.connect(self.set_ck_is_top_flat)

    def set_ck_is_top_flat(self, is_checked):
        """Signal to set the shape of the top of the hole."""
        self.draft.set("top_flat", is_checked)
        self.draft_changed()
