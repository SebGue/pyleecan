from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m62.ui_p_hole_m62 import (
    Ui_PHoleM62,
)
from pyleecan.slot.hole_m62 import HoleM62


class PHoleM62(Ui_PHoleM62, HolePage):
    """Page to set the Hole Type 62"""

    # Information for WHoleMag
    hole_name = "Hole Type 62"
    hole_type = HoleM62
    fields = ("W0", "H0", "H1")
    unit_combos = {"W0": ("m", "rad", "deg")}
    mats = {"w_mat_0": "magnet_0"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    image = "HoleM62_mag_int_rotor"
    empty_image = "HoleM62_empty_int_rotor"

    def init_page(self):
        """Setup of the other widgets of the page"""
        super().init_page()
        self.ck_is_radial.setChecked(self.hole.W0_is_rad)
        self.ck_is_radial.toggled.connect(self.set_ck_is_radial)

    def set_ck_is_radial(self, is_checked):
        """Signal to set an angle or a width, according to the checkbox"""
        if is_checked != self.hole.W0_is_rad:
            self.c_W0_unit.setCurrentIndex(1 if is_checked else 0)

    def set_unit(self, name, index):
        """Signal to update the unit of a field and the type of its dimension"""
        super().set_unit(name, index)
        self.ck_is_radial.setChecked(self.hole.W0_is_rad)

    def get_image(self):
        """Name of the schematics to show"""
        if self.has_magnet() and self.hole.W0_is_rad:
            return "HoleM62_mag_int_rotor_radial"
        return super().get_image()
