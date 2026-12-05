"""Page to set the Slot Magnet Type 17 (no field: the length of the magnet)."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot17.ui_pm_slot17 import Ui_PMSlot17
from pyleecan.gui.utils.draft import Draft, missing_fields, missing_message
from pyleecan.slot.slot_m17 import SlotM17


class PMSlot17(Ui_PMSlot17, MagPage):
    """Page to set the Slot Magnet Type 17 (no field: the length of the magnet)."""

    # Information for Slot combobox
    slot_name = "Cylindrical magnet (no lamination)"
    """Name of the slot in the combobox"""
    slot_type = SlotM17
    """Slot class of the page"""
    is_yoke = False
    """False if the lamination can have no yoke (magnet only)"""

    @classmethod
    def check(cls, lam):
        """Message of what is wrong in the magnet (None: valid)."""
        missing = missing_message(missing_fields(lam.magnet, ("Lmag",)))
        return missing or super().check(lam)

    def init_page(self):
        """Setup of the other widgets of the page."""
        super().init_page()
        magnet = self.edited_lamination.magnet
        if magnet.Lmag is None:
            magnet.Lmag = self.edited_lamination.L1
        self.magnet_draft = Draft(magnet, ("Lmag",))
        self.drafts.append(self.magnet_draft)
        self.add_field(
            self.magnet_draft, "Lmag", label=self.in_Lmag, unit_label=self.unit_Lmag
        )

    def set_object(self, obj):
        """Put the object in the machine."""
        self.edited_lamination.magnet.Lmag = self.magnet_draft.obj.Lmag
        super().set_object(obj)
