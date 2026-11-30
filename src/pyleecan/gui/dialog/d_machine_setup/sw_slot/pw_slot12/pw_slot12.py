from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot12.ui_pw_slot12 import Ui_PWSlot12
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w12 import SlotW12


class PWSlot12(Ui_PWSlot12, SlotPage):
    """Page to set the Slot Type 12"""

    # Information for Slot combobox
    slot_name = "Slot Type 12"
    slot_type = SlotW12
    fields = ("R1", "R2", "H0", "H1")
    image = "SlotW12_wind_ext_stator"
    wedge_image = "SlotW12_wedge_full_ext_stator"
