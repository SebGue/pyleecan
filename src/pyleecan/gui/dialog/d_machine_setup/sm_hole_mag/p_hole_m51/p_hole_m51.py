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
    """Page to set the Hole Type 51"""

    # Information for WHoleMag
    hole_name = "Hole Type 51"
    hole_type = HoleM51
    fields = ("W0", "W1", "W2", "W3", "W4", "W5", "W6", "W7", "H0", "H1", "H2")
    magnet_fields = ("W2", "W3", "W4", "W5", "W6", "W7")
    mats = {
        "w_mat_0": "mat_void",
        "w_mat_1": "magnet_0",
        "w_mat_2": "magnet_1",
        "w_mat_3": "magnet_2",
    }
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
    empty_image = "HoleM51_empty_int_rotor"
