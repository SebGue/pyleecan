"""Base of the pages to set a slot, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from math import isfinite

from pyleecan._core.errors import SlotCheckError
from pyleecan._core.incomplete import incomplete_object, set_empty
from pyleecan.gui.utils.draft import missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage

H1_UNITS = ("m", "rad", "deg")
"""Units of a wedge height"""


class SlotPage(DraftPage):
    """Page to set a slot."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        w_out: Any
        """Widget of the .ui file"""
        g_wedge: Any
        """Group box of the .ui file"""
        w_wedge_mat: Any
        """Widget of the .ui file"""

    # Information for Slot combobox, of each page
    slot_name = None
    """Name of the slot in the combobox"""
    slot_type = None
    """Slot class of the page"""
    is_yoke = True
    """False if the lamination can have no yoke (magnet only)"""
    direct_fields = ("wedge_mat",)
    """Fields set in the object of the machine, which the draft follows (materials)"""
    wedge_image = None
    """Schematics of the slot with a wedge (None: no wedge)"""

    def __init__(
        self, lamination=None, material_dict=None, notch_obj=None, machine=None
    ):
        """Initialize the page according to the lamination.

        Parameters
        ----------
        self : SlotPage
            A SlotPage widget
        lamination : Lamination
            current lamination to edit
        material_dict: dict
            Materials dictionary (library + machine)
        notch_obj : Notch
            Notch the slot is the shape of (None: slot)
        machine : Machine
            Machine of the lamination, whose materials can be edited
        """
        self.edited_lamination: Any = lamination  # Possibly not finished
        self.material_dict = material_dict
        self.notch_obj: Any = notch_obj
        self.is_notch = notch_obj is not None  # Read by w_out
        self.machine = machine
        self.start(self.edited_lamination.slot)

    @classmethod
    def all_fields(cls):
        """Fields set by the user: the ones of the page, and Zs (SWSlot)."""
        return ("Zs", *cls.fields)

    @classmethod
    def check(cls, lam):
        """Check that the slot of a lamination is set and valid.

        Parameters
        ----------
        lam: LamSlotWind
            Lamination to check

        Returns
        -------
        error: str
            Error message (return None if no error)
        """
        missing = missing_message(missing_fields(lam.slot, cls.needed_fields(lam.slot)))
        if missing:
            return missing
        # Constraints
        try:
            cls.check_design(lam)
        except SlotCheckError as error:
            return str(error)
        except Exception as error:  # Values without geometry
            return "Unable to compute the slot: " + str(error)
        # Output
        try:
            yoke_height = lam.comp_height_yoke()
        except Exception as error:
            return "Unable to compute yoke height: " + str(error)
        if yoke_height <= 0 and cls.is_yoke:
            return "The slot height is greater than the lamination !"
        try:  # Geometry not possible
            surface = lam.slot.comp_surface(lam=lam)
            lam.slot.comp_surface_active(lam=lam)
        except Exception as error:
            return "Unable to compute the slot: " + str(error)
        if not isfinite(surface):
            return "Unable to compute the slot: no geometry with these values"
        return None

    @classmethod
    def check_design(cls, lam):
        """Design rules of the slot.

        Raises
        ------
        SlotCheckError
            Slot not valid
        """
        lam.slot.check(lam=lam)

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return self.check(self.lamination)

    def comp_output(self):
        """Update the output with the computed values."""
        self.w_out.comp_output()

    def get_image(self):
        """Name of the schematics to show."""
        if self.wedge_image is not None and self.g_wedge.isChecked():
            return self.wedge_image
        return self.image

    def get_object(self):
        """Object of the machine."""
        return self.edited_lamination.slot

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.w_out

    def init_page(self):
        """Setup of the other widgets of the page."""
        if self.wedge_image is not None:
            self.init_wedge()

    def init_wedge(self):
        """Setup of the widgets of the wedge."""
        self.g_wedge.setChecked(self.slot.wedge_mat is not None)
        self.w_wedge_mat.setText("Wedge Material")
        mat_type = self.edited_lamination.mat_type
        if mat_type is not None and mat_type.name not in ["", None]:
            self.w_wedge_mat.def_mat = mat_type.name
        else:
            self.w_wedge_mat.def_mat = "M400-50A"
        self.mat_widgets = (self.w_wedge_mat,)
        self.update_wedge_mat()
        self.g_wedge.toggled.connect(self.set_wedge)
        self.w_wedge_mat.saveNeeded.connect(self.draft_changed)

    @property
    def lamination(self):
        """Lamination with the slot being edited (the output is computed on it)."""
        return self.edited_lamination.model_copy(update={"slot": self.draft.obj})

    def set_object(self, obj):
        """Put the object in the machine."""
        self.edited_lamination.slot = obj

    def set_wedge(self):
        """Setup the slot wedge according to the GUI."""
        if not self.g_wedge.isChecked():
            self.get_object().wedge_mat = None
        self.update_wedge_mat()
        self.draft_changed()

    @property
    def slot(self):
        """Slot being edited (draft)."""
        return self.draft.obj

    def update_wedge_mat(self):
        """List of the materials (the default one is set if there is none)."""
        if self.g_wedge.isChecked():
            self.w_wedge_mat.update_widget(
                self.get_object(), "wedge_mat", self.material_dict
            )


def empty_slot(page, Zs=None):
    """New slot for a page, with the fields to fill empty."""
    slot = incomplete_object(page.slot_type)
    for name in page.all_fields() if issubclass(page, SlotPage) else ("Zs",):
        set_empty(slot, name)
    if Zs is not None:
        slot.Zs = Zs
    return slot


class ToothPage(SlotPage):
    """Page of a slot whose widths W1 and W2 can come from a constant tooth width W3."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        is_cst_tooth: Any
        """Check box of the .ui file"""
        lf_W1: Any
        """Field (float) of the .ui file"""
        lf_W2: Any
        """Field (float) of the .ui file"""
        lf_W3: Any
        """Field (float) of the .ui file"""

    cst_tooth_image = None
    """Schematics of the slot with a constant tooth width"""
    cst_tooth_wedge_image = None
    """Schematics of the slot with a constant tooth width and a wedge"""

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        slot = self.slot
        # Mode of the fields set (they can disagree in a file)
        if slot.W3 is not None and slot.W1 is None and slot.W2 is None:
            slot.is_cstt_tooth = True
        elif slot.W3 is None and slot.W1 is not None and slot.W2 is not None:
            slot.is_cstt_tooth = False
        self.clear_widths()

    def init_page(self):
        """Setup of the other widgets of the page."""
        super().init_page()
        self.is_cst_tooth.setChecked(self.slot.is_cstt_tooth)
        self.enable_widths()
        self.is_cst_tooth.toggled.connect(self.set_is_cst_tooth)

    def clear_widths(self):
        """W1 and W2 are computed from W3 again (by the methods of the slot)."""
        if self.slot.is_cstt_tooth:
            self.slot.W1 = None
            self.slot.W2 = None

    def enable_widths(self):
        """Enable the widths which are not computed (constant tooth or slot)."""
        is_cst_tooth = self.slot.is_cstt_tooth
        self.lf_W1.setEnabled(not is_cst_tooth)
        self.lf_W2.setEnabled(not is_cst_tooth)
        self.lf_W3.setEnabled(is_cst_tooth)

    def set_is_cst_tooth(self, is_checked):
        """Signal to set the correct mode (constant tooth or slot) according to
        the checkbox.

        Parameters
        ----------
        self : ToothPage
            A ToothPage object
        is_checked : bool
            State of the checkbox
        """
        # The widths of the other mode are not errors any more
        for name in ("W1", "W2", "W3"):
            self.draft.errors.pop(name, None)
        self.draft.set("is_cstt_tooth", is_checked)
        if is_checked:
            self.clear_widths()
        else:  # W1 and W2 stay as computed
            self.draft.set("W3", None)
        for name in ("W1", "W2", "W3"):
            self.float_fields[name].show_value()
        self.enable_widths()
        self.draft_changed()

    def draft_changed(self):
        """Update the page and the machine after an edit, the computed widths emptied."""
        self.clear_widths()
        super().draft_changed()

    def get_image(self):
        """Name of the schematics to show."""
        if not self.is_cst_tooth.isChecked():
            return super().get_image()
        if self.g_wedge.isChecked():
            return self.cst_tooth_wedge_image
        return self.cst_tooth_image

    @classmethod
    def needed_fields(cls, obj):
        """Fields to fill, which can depend on the value of others."""
        unused = ("W1", "W2") if obj.is_cstt_tooth else ("W3",)
        return tuple(name for name in cls.all_fields() if name not in unused)

    @classmethod
    def check_design(cls, lam):
        """Check of the object of the page, raises its errors."""
        if lam.slot.is_cstt_tooth:
            lam.slot._comp_W(lam=lam)
        super().check_design(lam)


class WedgeTypePage(SlotPage):
    """Page of a slot with two types of wedge."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        c_wedge_type: Any
        """Combobox of the .ui file"""

    wedge_type_image = None
    """Schematics with the wedge of type 1"""

    def init_page(self):
        """Setup of the other widgets of the page."""
        super().init_page()
        self.c_wedge_type.clear()
        self.c_wedge_type.addItems(["Full opening", "Standard"])
        self.c_wedge_type.setCurrentIndex(self.slot.wedge_type)
        self.c_wedge_type.currentIndexChanged.connect(self.set_type_wedge)

    def set_wedge(self):
        """Signal to add or remove the wedge."""
        if not self.g_wedge.isChecked():
            self.c_wedge_type.setCurrentIndex(0)
        super().set_wedge()

    def set_type_wedge(self, index):
        """Signal to update the type of the wedge.

        Parameters
        ----------
        self : WedgeTypePage
            A WedgeTypePage object
        index : int
            Current index of the combobox
        """
        self.draft.set("wedge_type", index)
        self.draft_changed()

    def get_image(self):
        """Name of the schematics to show."""
        if self.g_wedge.isChecked() and self.slot.wedge_type == 1:
            return self.wedge_type_image
        return super().get_image()
