from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot29.ui_pw_slot29 import Ui_PWSlot29
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import WedgeTypePage
from pyleecan.slot.slot_w29 import SlotW29


class PWSlot29(Ui_PWSlot29, WedgeTypePage):
    """Page to set the Slot Type 29"""

    # Information for Slot combobox
    slot_name = "Slot Type 29"
    slot_type = SlotW29
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")
    image = "SlotW29_wind_ext_stator"
    wedge_image = "SlotW29_wedge_full_ext_stator"
    wedge_type_image = "SlotW29_wedge_type_1_ext_stator"
