"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot22.ui_pw_slot22 import Ui_PWSlot22


class Gen_PWSlot22(Ui_PWSlot22):
    def setupUi(self, PWSlot22):
        """Set the widget limits and help texts (class information)"""
        Ui_PWSlot22.setupUi(self, PWSlot22)
        # Setup of in_W0
        txt = self.tr('Slot isthmus orthoradial angular width.')
        self.in_W0.setWhatsThis(txt)
        self.in_W0.setToolTip(txt)

        # Setup of lf_W0
        self.lf_W0.validator().setBottom(0)
        txt = self.tr('Slot isthmus orthoradial angular width.')
        self.lf_W0.setWhatsThis(txt)
        self.lf_W0.setToolTip(txt)

        # Setup of in_W2
        txt = self.tr('Angle between slot edges')
        self.in_W2.setWhatsThis(txt)
        self.in_W2.setToolTip(txt)

        # Setup of lf_W2
        self.lf_W2.validator().setBottom(0)
        txt = self.tr('Angle between slot edges')
        self.lf_W2.setWhatsThis(txt)
        self.lf_W2.setToolTip(txt)

        # Setup of in_H0
        txt = self.tr('Slot isthmus radial height.')
        self.in_H0.setWhatsThis(txt)
        self.in_H0.setToolTip(txt)

        # Setup of lf_H0
        self.lf_H0.validator().setBottom(0)
        txt = self.tr('Slot isthmus radial height.')
        self.lf_H0.setWhatsThis(txt)
        self.lf_H0.setToolTip(txt)

        # Setup of in_H2
        txt = self.tr('Slot radial height below wedge ')
        self.in_H2.setWhatsThis(txt)
        self.in_H2.setToolTip(txt)

        # Setup of lf_H2
        self.lf_H2.validator().setBottom(0)
        txt = self.tr('Slot radial height below wedge ')
        self.lf_H2.setWhatsThis(txt)
        self.lf_H2.setToolTip(txt)
