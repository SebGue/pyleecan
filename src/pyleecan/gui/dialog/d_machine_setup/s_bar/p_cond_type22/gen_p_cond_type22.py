"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type22.ui_p_cond_type22 import Ui_PCondType22


class Gen_PCondType22(Ui_PCondType22):
    def setupUi(self, PCondType22):
        """Set the widget limits and help texts (class information)"""
        Ui_PCondType22.setupUi(self, PCondType22)
        # Setup of w_mat
        txt = self.tr('Material of the conductor')
        self.w_mat.setWhatsThis(txt)
        self.w_mat.setToolTip(txt)
