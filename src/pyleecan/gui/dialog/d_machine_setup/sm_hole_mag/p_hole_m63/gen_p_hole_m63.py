"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m63.ui_p_hole_m63 import Ui_PHoleM63


class Gen_PHoleM63(Ui_PHoleM63):
    def setupUi(self, PHoleM63):
        """Set the widget limits and help texts (class information)"""
        Ui_PHoleM63.setupUi(self, PHoleM63)
        # Setup of in_W0
        txt = self.tr('Length or Angle Opening')
        self.in_W0.setWhatsThis(txt)
        self.in_W0.setToolTip(txt)

        # Setup of lf_W0
        self.lf_W0.validator().setBottom(0)
        txt = self.tr('Length or Angle Opening')
        self.lf_W0.setWhatsThis(txt)
        self.lf_W0.setToolTip(txt)

        # Setup of in_H0
        txt = self.tr('Distance from the lamination bore')
        self.in_H0.setWhatsThis(txt)
        self.in_H0.setToolTip(txt)

        # Setup of lf_H0
        self.lf_H0.validator().setBottom(0)
        txt = self.tr('Distance from the lamination bore')
        self.lf_H0.setWhatsThis(txt)
        self.lf_H0.setToolTip(txt)

        # Setup of in_H1
        txt = self.tr('Magnet height')
        self.in_H1.setWhatsThis(txt)
        self.in_H1.setToolTip(txt)

        # Setup of lf_H1
        self.lf_H1.validator().setBottom(0)
        txt = self.tr('Magnet height')
        self.lf_H1.setWhatsThis(txt)
        self.lf_H1.setToolTip(txt)
