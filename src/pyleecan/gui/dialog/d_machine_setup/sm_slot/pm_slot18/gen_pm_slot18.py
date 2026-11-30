"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot18.ui_pm_slot18 import Ui_PMSlot18


class Gen_PMSlot18(Ui_PMSlot18):
    def setupUi(self, PMSlot18):
        """Set the widget limits and help texts (class information)"""
        Ui_PMSlot18.setupUi(self, PMSlot18)
        # Setup of in_H0
        txt = self.tr('Magnet Height')
        self.in_H0.setWhatsThis(txt)
        self.in_H0.setToolTip(txt)

        # Setup of lf_H0
        self.lf_H0.validator().setBottom(0)
        txt = self.tr('Magnet Height')
        self.lf_H0.setWhatsThis(txt)
        self.lf_H0.setToolTip(txt)
