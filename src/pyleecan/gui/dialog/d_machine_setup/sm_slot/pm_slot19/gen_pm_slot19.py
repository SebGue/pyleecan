"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot19.ui_pm_slot19 import Ui_PMSlot19


class Gen_PMSlot19(Ui_PMSlot19):
    def setupUi(self, PMSlot19):
        """Set the widget limits and help texts (class information)"""
        Ui_PMSlot19.setupUi(self, PMSlot19)
        # Setup of in_W0
        txt = self.tr('Slot/magnet width. (top)')
        self.in_W0.setWhatsThis(txt)
        self.in_W0.setToolTip(txt)

        # Setup of lf_W0
        self.lf_W0.validator().setBottom(0)
        txt = self.tr('Slot/magnet width. (top)')
        self.lf_W0.setWhatsThis(txt)
        self.lf_W0.setToolTip(txt)

        # Setup of in_W1
        txt = self.tr('Slot/magnet width. (bottom)')
        self.in_W1.setWhatsThis(txt)
        self.in_W1.setToolTip(txt)

        # Setup of lf_W1
        self.lf_W1.validator().setBottom(0)
        txt = self.tr('Slot/magnet width. (bottom)')
        self.lf_W1.setWhatsThis(txt)
        self.lf_W1.setToolTip(txt)

        # Setup of in_H0
        txt = self.tr('Magnet Height')
        self.in_H0.setWhatsThis(txt)
        self.in_H0.setToolTip(txt)

        # Setup of lf_H0
        self.lf_H0.validator().setBottom(0)
        txt = self.tr('Magnet Height')
        self.lf_H0.setWhatsThis(txt)
        self.lf_H0.setToolTip(txt)
