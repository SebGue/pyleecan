from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot13.ui_pw_slot13 import Ui_PWSlot13
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, SlotPage
from pyleecan.slot.slot_w13 import SlotW13


class PWSlot13(Ui_PWSlot13, SlotPage):
    """Page to set the Slot Type 13"""

    # Information for Slot combobox
    slot_name = "Slot Type 13"
    slot_type = SlotW13
    fields = ("W0", "W1", "W2", "W3", "H0", "H1", "H2")
    unit_combos = {"H1": H1_UNITS}
    image = "SlotW13_wind_ext_stator"
    wedge_image = "SlotW13_wedge_full_ext_stator"
