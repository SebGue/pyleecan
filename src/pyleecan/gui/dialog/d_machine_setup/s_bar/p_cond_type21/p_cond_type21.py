"""Page to setup Conductor Type 21."""

from pyleecan.gui.dialog.d_machine_setup.s_bar.bar_page import BarPage
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type21.ui_p_cond_type21 import Ui_PCondType21
from pyleecan.machine.cond_type21 import CondType21


class PCondType21(Ui_PCondType21, BarPage):
    """Page to setup Conductor Type 21."""

    # Information for SBar combobox
    cond_name = "Rectangular bar"
    """Name of the conductor in the combobox"""
    cond_type = CondType21
    """Conductor class of the page"""
    fields = ("Hbar", "Wbar")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
