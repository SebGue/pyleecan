"""Page to set the Slot Circular."""

from pyleecan._core.errors import SlotCheckError
from pyleecan.gui.dialog.d_machine_setup.sm_slot.w_slot_circ.ui_w_slot_circ import Ui_WSlotCirc
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_circ import SlotCirc


class WSlotCirc(Ui_WSlotCirc, SlotPage):
    """Page to set the Slot Circular."""

    # Information for Slot combobox
    slot_name = "Circular Slot"
    """Name of the slot in the combobox"""
    notch_name = "Circular"
    """Name for the combobox of the notches (None: not a notch)"""
    slot_type = SlotCirc
    """Slot class of the page"""
    fields = ("W0", "H0")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""

    @classmethod
    def check_design(cls, lam):
        """Check of the object of the page, raises its errors."""
        for name in cls.fields:
            if getattr(lam.slot, name) <= 0:
                raise SlotCheckError(f"{name} must be higher than 0")
        super().check_design(lam)

    def get_image(self):
        """Name of the schematics to show."""
        names = ("int_rotor", "int_rot_old")
        if not self.edited_lamination.is_internal:
            names = ("ext_stator", "ext_sta_old")
        return "SlotCirc_empty_" + names[0 if self.slot.is_H0_bore else 1]

    def init_page(self):
        """Setup of the other widgets of the page."""
        self.c_H0_bore.setCurrentIndex(0 if self.slot.is_H0_bore else 1)
        self.c_H0_bore.currentIndexChanged.connect(self.set_H0_bore)

    def set_H0_bore(self, index):
        """Signal to update the definition of H0 according to the combobox.

        Parameters
        ----------
        self : WSlotCirc
            A WSlotCirc object
        index : int
            Current index of the combobox
        """
        self.draft.set("is_H0_bore", index == 0)
        self.draft_changed()
