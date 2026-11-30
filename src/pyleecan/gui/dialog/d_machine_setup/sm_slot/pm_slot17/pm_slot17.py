from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot17.ui_pm_slot17 import Ui_PMSlot17
from pyleecan.gui.tools.draft import Draft, missing_fields, missing_message
from pyleecan.gui.tools.float_field import FloatField
from pyleecan.slot.slot_m17 import SlotM17


class PMSlot17(Ui_PMSlot17, MagPage):
    """Page to set the Slot Magnet Type 17 (no field: the length of the magnet)"""

    # Information for Slot combobox
    slot_name = "Cylindrical magnet (no lamination)"
    slot_type = SlotM17
    is_yoke = False

    def init_page(self):
        super().init_page()
        magnet = self.edited_lamination.magnet
        if magnet.Lmag is None:
            magnet.Lmag = self.edited_lamination.L1
        self.magnet_draft = Draft(magnet, ("Lmag",))
        self.drafts.append(self.magnet_draft)
        field = FloatField(
            self.magnet_draft,
            "Lmag",
            self.lf_Lmag,
            label=self.in_Lmag,
            unit_label=self.unit_Lmag,
        )
        field.edit.editingFinished.connect(self.read_fields)
        self.float_fields["Lmag"] = field

    def put_in_lamination(self):
        self.edited_lamination.magnet.Lmag = self.magnet_draft.obj.Lmag
        super().put_in_lamination()

    @classmethod
    def check(cls, lam):
        missing = missing_message(missing_fields(lam.magnet, ("Lmag",)))
        return missing or super().check(lam)
