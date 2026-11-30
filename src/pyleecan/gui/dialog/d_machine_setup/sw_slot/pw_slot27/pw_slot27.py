from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot27.ui_pw_slot27 import Ui_PWSlot27
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w27 import SlotW27


class PWSlot27(Ui_PWSlot27, SlotPage):
    """Page to set the Slot Type 27"""

    # Information for Slot combobox
    slot_name = "Slot Type 27"
    slot_type = SlotW27
    fields = ("W0", "W1", "W2", "W3", "H0", "H1", "H2")
    image = "SlotW27_wind_ext_stator"
    wedge_image = "SlotW27_wedge_full_ext_stator"
