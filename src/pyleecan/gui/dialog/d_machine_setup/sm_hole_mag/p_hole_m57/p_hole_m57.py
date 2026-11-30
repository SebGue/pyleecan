from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m57.ui_p_hole_m57 import (
    Ui_PHoleM57,
)
from pyleecan.slot.hole_m57 import HoleM57


class PHoleM57(Ui_PHoleM57, HolePage):
    """Page to set the Hole Type 57"""

    # Information for WHoleMag
    hole_name = "Hole Type 57"
    hole_type = HoleM57
    fields = ("W0", "W1", "W2", "W3", "W4", "H1", "H2")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0", "w_mat_2": "magnet_1"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    empty_image = "HoleM57_empty_int_rotor"
