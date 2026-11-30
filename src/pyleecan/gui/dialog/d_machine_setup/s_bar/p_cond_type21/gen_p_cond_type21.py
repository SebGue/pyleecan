"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type21.ui_p_cond_type21 import Ui_PCondType21


class Gen_PCondType21(Ui_PCondType21):
    def setupUi(self, PCondType21):
        """Set the widget limits and help texts (class information)"""
        Ui_PCondType21.setupUi(self, PCondType21)
        # Setup of w_mat
        txt = self.tr('Material of the conductor')
        self.w_mat.setWhatsThis(txt)
        self.w_mat.setToolTip(txt)

        # Setup of lf_Hbar
        self.lf_Hbar.validator().setBottom(0)
        txt = self.tr('Bar height')
        self.lf_Hbar.setWhatsThis(txt)
        self.lf_Hbar.setToolTip(txt)

        # Setup of in_Hbar
        txt = self.tr('Bar height')
        self.in_Hbar.setWhatsThis(txt)
        self.in_Hbar.setToolTip(txt)

        # Setup of in_Wbar
        txt = self.tr('Bar width')
        self.in_Wbar.setWhatsThis(txt)
        self.in_Wbar.setToolTip(txt)

        # Setup of lf_Wbar
        self.lf_Wbar.validator().setBottom(0)
        txt = self.tr('Bar width')
        self.lf_Wbar.setWhatsThis(txt)
        self.lf_Wbar.setToolTip(txt)
