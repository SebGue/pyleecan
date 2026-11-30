"""Limits and help texts of the widgets of gen_list.json.

Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).
"""
from pyleecan.gui.tools.w_import.w_import_excel.ui_w_import_excel import Ui_WImportExcel


class Gen_WImportExcel(Ui_WImportExcel):
    def setupUi(self, WImportExcel):
        """Set the widget limits and help texts (class information)"""
        Ui_WImportExcel.setupUi(self, WImportExcel)
        # Setup of in_range
        txt = self.tr('list of Excel column letters and column ranges (e.g. "A:E" or "A,C,E:F")')
        self.in_range.setWhatsThis(txt)
        self.in_range.setToolTip(txt)

        # Setup of le_range
        txt = self.tr('list of Excel column letters and column ranges (e.g. "A:E" or "A,C,E:F")')
        self.le_range.setWhatsThis(txt)
        self.le_range.setToolTip(txt)
