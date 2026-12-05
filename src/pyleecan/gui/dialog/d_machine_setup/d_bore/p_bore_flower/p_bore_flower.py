"""Page to set the BoreFlower."""

from pyleecan.gui.dialog.d_machine_setup.d_bore.bore_page import BorePage
from pyleecan.gui.dialog.d_machine_setup.d_bore.p_bore_flower.ui_p_bore_flower import Ui_PBoreFlower
from pyleecan.machine.bore_flower import BoreFlower


class PBoreFlower(Ui_PBoreFlower, BorePage):
    """Page to set the BoreFlower."""

    # Information for bore combobox
    bore_name = "Bore Flower"
    """Name of the bore shape in the combobox"""
    bore_type = BoreFlower
    """Bore class of the page"""
    fields = ("Rarc",)
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
