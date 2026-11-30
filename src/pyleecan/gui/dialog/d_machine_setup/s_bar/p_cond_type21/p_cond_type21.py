from pyleecan.gui.dialog.d_machine_setup.s_bar.bar_page import BarPage
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type21.ui_p_cond_type21 import Ui_PCondType21
from pyleecan.machine.cond_type21 import CondType21


class PCondType21(Ui_PCondType21, BarPage):
    """Page to setup Conductor Type 21"""

    # Information for SBar combobox
    cond_name = "Rectangular bar"
    cond_type = CondType21
    fields = ("Hbar", "Wbar")
