from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot10.ui_pw_slot10 import Ui_PWSlot10
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, SlotPage
from pyleecan.slot.slot_w10 import SlotW10


class PWSlot10(Ui_PWSlot10, SlotPage):
    """Page to set the Slot Type 10"""

    # Information for Slot combobox
    slot_name = "Slot Type 10"
    slot_type = SlotW10
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")
    unit_combos = {"H1": H1_UNITS}
    image = "SlotW10_wind_ext_stator"
    wedge_image = "SlotW10_wedge_full_ext_stator"
