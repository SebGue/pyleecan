from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m53.ui_p_hole_m53 import (
    Ui_PHoleM53,
)
from pyleecan.slot.hole_m53 import HoleM53


class PHoleM53(Ui_PHoleM53, HolePage):
    """Page to set the Hole Type 53"""

    # Information for WHoleMag
    hole_name = "Hole Type 53"
    hole_type = HoleM53
    fields = ("W1", "W2", "W3", "W4", "H0", "H1", "H2", "H3")
    mats = {"w_mat_0": "mat_void", "w_mat_1": "magnet_0", "w_mat_2": "magnet_1"}
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
        (
            "out_W5",
            "W5",
            "m",
            lambda hole, lam: hole.comp_W5(lam=lam),
        ),
    )
    empty_image = "HoleM53_empty_int_rotor"
