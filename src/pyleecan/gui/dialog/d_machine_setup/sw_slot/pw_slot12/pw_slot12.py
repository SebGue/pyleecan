"""Page to set the Slot Type 12."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot12.ui_pw_slot12 import Ui_PWSlot12
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w12 import SlotW12


class PWSlot12(Ui_PWSlot12, SlotPage):
    """Page to set the Slot Type 12."""

    # Information for Slot combobox
    slot_name = "Slot Type 12"
    """Name of the slot in the combobox"""
    slot_type = SlotW12
    """Slot class of the page"""
    fields = ("R1", "R2", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotW12_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW12_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
