from pyleecan.gui.dialog.d_machine_setup.d_bore.bore_page import BorePage
from pyleecan.gui.dialog.d_machine_setup.d_bore.p_bore_sine_pole.ui_p_bore_sine_pole import Ui_PBoreSinePole
from pyleecan.machine.bore_sine_pole import BoreSinePole


class PBoreSinePole(Ui_PBoreSinePole, BorePage):
    """Page to set the BoreSinePole"""

    # Information for bore combobox
    bore_name = "Bore Sine Pole"
    bore_type = BoreSinePole
    fields = ("W0", "k", "delta_d", "delta_q")

    def init_draft(self):
        """Values of the draft to set before the page shows them"""
        if self.bore.k in (None, 0):
            self.draft.set("k", 1)
