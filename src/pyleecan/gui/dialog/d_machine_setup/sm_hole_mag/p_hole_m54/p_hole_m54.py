from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m54.ui_p_hole_m54 import (
    Ui_PHoleM54,
)
from pyleecan.slot.hole_m54 import HoleM54


class PHoleM54(Ui_PHoleM54, HolePage):
    """Page to set the Hole Type 54"""

    # Information for WHoleMag
    hole_name = "Hole Type 54"
    hole_type = HoleM54
    fields = ("W0", "R1", "H0", "H1")
    mats = {"w_mat_0": "mat_void"}
    outputs = (OUT_SURFACE,)
