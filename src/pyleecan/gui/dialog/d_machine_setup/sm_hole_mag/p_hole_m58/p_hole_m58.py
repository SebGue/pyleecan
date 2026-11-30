from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m58.ui_p_hole_m58 import (
    Ui_PHoleM58,
)
from pyleecan.slot.hole_m58 import HoleM58


class PHoleM58(Ui_PHoleM58, HolePage):
    """Page to set the Hole Type 58"""

    # Information for WHoleMag
    hole_name = "Hole Type 58"
    hole_type = HoleM58
    fields = ("W0", "W1", "W2", "W3", "R0", "H0", "H1", "H2")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    empty_image = "HoleM58_empty_int_rotor"
