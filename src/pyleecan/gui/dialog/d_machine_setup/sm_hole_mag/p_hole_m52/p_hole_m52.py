from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_ALPHA,
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m52.ui_p_hole_m52 import (
    Ui_PHoleM52,
)
from pyleecan.slot.hole_m52 import HoleM52


class PHoleM52(Ui_PHoleM52, HolePage):
    """Page to set the Hole Type 52"""

    # Information for WHoleMag
    hole_name = "Hole Type 52"
    hole_type = HoleM52
    fields = ("W0", "W3", "H0", "H1", "H2")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
        OUT_ALPHA,
        (
            "out_W1",
            "W1",
            "m",
            lambda hole, lam: hole.comp_W1(lam=lam),
        ),
    )
    empty_image = "HoleM52_empty_int_rotor"
