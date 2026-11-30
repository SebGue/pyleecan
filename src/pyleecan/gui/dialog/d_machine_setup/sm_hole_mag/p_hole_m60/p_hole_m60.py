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
    """Page to set the Hole Type 60"""

    # Information for WHoleMag
    hole_name = "Hole Type 60"
    hole_type = HoleM60
    fields = ("W0", "W1", "W2", "W3", "H0", "H1")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0", "w_mat_2": "magnet_1"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    empty_image = "HoleM60_empty_int_rotor"
