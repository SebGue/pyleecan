from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_ALPHA,
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m50.ui_p_hole_m50 import (
    Ui_PHoleM50,
)
from pyleecan.slot.hole_m50 import HoleM50


class PHoleM50(Ui_PHoleM50, HolePage):
    """Page to set the Hole Type 50"""

    # Information for WHoleMag
    hole_name = "Hole Type 50"
    hole_type = HoleM50
    fields = ("W0", "W1", "W2", "W3", "W4", "H0", "H1", "H2", "H3", "H4")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0", "w_mat_2": "magnet_1"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
        OUT_ALPHA,
        (
            "out_W5",
            "Max magnet width",
            "m",
            lambda hole, lam: hole.W2 + hole.W4 + hole.comp_W5(lam=lam),
        ),
    )
    empty_image = "HoleM50_empty_int_rotor"
