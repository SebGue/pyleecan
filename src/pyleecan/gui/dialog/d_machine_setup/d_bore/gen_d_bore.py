"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.d_bore.ui_d_bore import Ui_DBore


class Gen_DBore(Ui_DBore):
    def setupUi(self, DBore):
        """Set the widget limits and help texts (class information)"""
        Ui_DBore.setupUi(self, DBore)
        # Setup of in_alpha
        txt = self.tr('Angular offset for the bore shape')
        self.in_alpha.setWhatsThis(txt)
        self.in_alpha.setToolTip(txt)

        # Setup of lf_alpha
        txt = self.tr('Angular offset for the bore shape')
        self.lf_alpha.setWhatsThis(txt)
        self.lf_alpha.setToolTip(txt)
