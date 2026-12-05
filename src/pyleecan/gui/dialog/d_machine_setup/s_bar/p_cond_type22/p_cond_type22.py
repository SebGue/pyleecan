"""Page to setup Conductor Type 22."""

from pyleecan.gui.dialog.d_machine_setup.s_bar.bar_page import BarPage
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type22.ui_p_cond_type22 import Ui_PCondType22
from pyleecan.machine.cond_type22 import CondType22


class PCondType22(Ui_PCondType22, BarPage):
    """Page to setup Conductor Type 22."""

    # Information for SBar combobox
    cond_name = "Die cast bar"
    """Name of the conductor in the combobox"""
    cond_type = CondType22
    """Conductor class of the page"""

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        # The bar fills the slot
        rotor = self.machine.rotor
        Sbar = rotor.slot.comp_surface(lam=rotor)
        if self.draft.obj.Sbar != Sbar:
            self.draft.set("Sbar", Sbar)
