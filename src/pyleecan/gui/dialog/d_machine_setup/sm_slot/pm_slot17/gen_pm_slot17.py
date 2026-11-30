"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot17.ui_pm_slot17 import Ui_PMSlot17


class Gen_PMSlot17(Ui_PMSlot17):
    def setupUi(self, PMSlot17):
        """Set the widget limits and help texts (class information)"""
        Ui_PMSlot17.setupUi(self, PMSlot17)
        # Setup of in_Lmag
        txt = self.tr('Magnet axial length')
        self.in_Lmag.setWhatsThis(txt)
        self.in_Lmag.setToolTip(txt)

        # Setup of lf_Lmag
        self.lf_Lmag.validator().setBottom(0)
        txt = self.tr('Magnet axial length')
        self.lf_Lmag.setWhatsThis(txt)
        self.lf_Lmag.setToolTip(txt)
