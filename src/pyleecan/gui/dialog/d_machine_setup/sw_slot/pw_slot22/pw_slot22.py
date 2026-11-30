from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot22.ui_pw_slot22 import Ui_PWSlot22
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w22 import SlotW22


class PWSlot22(Ui_PWSlot22, SlotPage):
    """Page to set the Slot Type 22"""

    # Information for Slot combobox
    slot_name = "Slot Type 22"
    slot_type = SlotW22
    fields = ("W0", "W2", "H0", "H2")
    unit_combos = {"W0": ("rad", "deg"), "W2": ("rad", "deg")}
    image = "SlotW22_wind_ext_stator"
    wedge_image = "SlotW22_wedge_full_ext_stator"
