from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot21.ui_pw_slot21 import Ui_PWSlot21
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, SlotPage
from pyleecan.slot.slot_w21 import SlotW21


class PWSlot21(Ui_PWSlot21, SlotPage):
    """Page to set the Slot Type 21"""

    # Information for Slot combobox
    slot_name = "Slot Type 21"
    slot_type = SlotW21
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")
    unit_combos = {"H1": H1_UNITS}
    image = "SlotW21_wind_ext_stator"
    wedge_image = "SlotW21_wedge_full_ext_stator"
