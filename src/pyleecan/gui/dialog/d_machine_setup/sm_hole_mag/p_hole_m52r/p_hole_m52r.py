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
    """Page to set the Hole Type 52R"""

    # Information for WHoleMag
    hole_name = "Hole Type 52R"
    hole_type = HoleM52R
    fields = ("W0", "W1", "H0", "H1", "H2", "R0")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
        OUT_ALPHA,
    )
    empty_image = "HoleM52R_empty_int_rotor"
