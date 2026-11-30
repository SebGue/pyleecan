"""Base of the pages to set a slot, on a draft."""

from functools import partial

from PySide6.QtCore import Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QLabel, QListView, QWidget

from pyleecan._core.errors import SlotCheckError
from pyleecan._core.incomplete import set_empty
from pyleecan.gui import gui_option
from pyleecan.gui.resources import pixmap_dict
from pyleecan.gui.tools.draft import Draft, missing_fields, missing_message
from pyleecan.gui.tools.float_field import FloatField

H1_UNITS = ("m", "rad", "deg")
"""Units of a wedge height"""


class SlotPage(QWidget):
    """Page to set a slot

    The page edits a draft of the slot. The lamination gets it at each edit, when it is
    valid, and as it is (empty fields) when the user leaves the page or saves
    (``apply_draft``), and ``draftApplied`` is emitted.

    A page is a class ``(Ui_X, SlotPage)``, with the attributes below.
    """

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    # The lamination has a new slot object
    draftApplied = Signal()
    # Information for Slot combobox, of each page
    slot_name = None
    slot_type = None
    fields = ()
    """Fields of the slot set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos = {}
    """Units of the fields having a combobox to choose it (widget c_X_unit); the field
    X_is_rad is set as well, if the class has it"""
    is_yoke = True
    """False if the lamination can have no yoke (magnet only)"""
    image = None
    """Schematics of the slot (None: the one of the .ui file)"""
    wedge_image = None
    """Schematics of the slot with a wedge (None: no wedge)"""

    def __init__(
        self, lamination=None, material_dict=None, notch_obj=None, machine=None
    ):
        """Initialize the page according to the lamination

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
        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)
        self.edited_lamination = lamination
        self.material_dict = material_dict
        self.notch_obj = notch_obj
        self.is_notch = notch_obj is not None  # Read by w_out
        self.machine = machine
        self.is_missing_shown = False  # Until the first try to leave the page

        self.draft = Draft(lamination.slot, self.all_fields())
        self.drafts = [self.draft]  # With the ones of the page
        self.init_draft()

        self.out_problem = QLabel(self)
        self.out_problem.setObjectName("out_problem")
        self.out_problem.setWordWrap(True)
        self.out_problem.setStyleSheet("QLabel { color: #d03030; }")
        w_out = self.get_out_widget()
        layout = w_out.parentWidget().layout()
        layout.insertWidget(layout.indexOf(w_out), self.out_problem)

        self.float_fields = {}
        for name in self.fields:
            self.init_field(name)
        if self.wedge_image is not None:
            self.init_wedge()
        self.init_page()
        self.update_page()

    def init_draft(self):
        """Values of the draft to set before the page shows them"""

    def init_page(self):
        """Setup of the other widgets of a page"""

    def init_field(self, name):
        """Link the widgets of a field to the draft"""
        unit = None
        if name in self.unit_combos:
            units = self.unit_combos[name]
            unit = "rad" if getattr(self.slot, f"{name}_is_rad", False) else units[0]
            combo = getattr(self, f"c_{name}_unit")
            combo.setView(QListView(combo))
            if "m" in units:  # Unit chosen by the user
                combo.clear()
                names = {"m": gui_option.unit.get_m_name(), "rad": "rad", "deg": "°"}
                combo.addItems([f"[{names[key]}]" for key in units])
            combo.setCurrentIndex(units.index(unit))
            combo.currentIndexChanged.connect(partial(self.set_unit, name))
        field = FloatField(
            self.draft,
            name,
            getattr(self, f"lf_{name}"),
            label=getattr(self, f"in_{name}", None),
            unit_label=getattr(self, f"unit_{name}", None),
            unit=unit,
        )
        field.edit.editingFinished.connect(self.read_fields)
        self.float_fields[name] = field

    def set_unit(self, name, index):
        """Signal to update the unit of a field according to its combobox

        Parameters
        ----------
        self : SlotPage
            A SlotPage object
        name : str
            Name of the field
        index : int
            Current index of the combobox
        """
        unit = self.unit_combos[name][index]
        if f"{name}_is_rad" in type(self.slot).model_fields:
            self.draft.set(f"{name}_is_rad", unit != "m")
        field = self.float_fields[name]
        field.edit.unit = unit
        field.read(force=True)  # Same text, other value
        self.draft_changed()

    def init_wedge(self):
        """Setup of the widgets of the wedge"""
        self.g_wedge.setChecked(self.slot.wedge_mat is not None)
        self.w_wedge_mat.setText("Wedge Material")
        mat_type = self.edited_lamination.mat_type
        if mat_type is not None and mat_type.name not in ["", None]:
            self.w_wedge_mat.def_mat = mat_type.name
        else:
            self.w_wedge_mat.def_mat = "M400-50A"
        self.update_wedge_mat()
        self.g_wedge.toggled.connect(self.set_wedge)
        self.w_wedge_mat.saveNeeded.connect(self.set_wedge)

    def update_wedge_mat(self):
        """List of the materials (the default one is set if there is none)"""
        if self.g_wedge.isChecked():
            self.w_wedge_mat.update(self.slot, "wedge_mat", self.material_dict)

    def set_wedge(self):
        """Setup the slot wedge according to the GUI"""
        if not self.g_wedge.isChecked():
            self.draft.set("wedge_mat", None)
        self.update_wedge_mat()
        self.draft.is_edited = True  # wedge_mat is set by w_wedge_mat
        self.draft_changed()

    def get_image(self):
        """Name of the schematics to show"""
        if self.wedge_image is not None and self.g_wedge.isChecked():
            return self.wedge_image
        return self.image

    @classmethod
    def all_fields(cls):
        """Fields set by the user: the ones of the page, and Zs (SWSlot)"""
        return ("Zs", *cls.fields)

    @classmethod
    def needed_fields(cls, slot):
        """Fields to fill, which can depend on the value of others"""
        return cls.all_fields()

    @property
    def slot(self):
        """Slot being edited (draft)"""
        return self.draft.obj

    @property
    def lamination(self):
        """Lamination with the slot being edited (the output is computed on it)"""
        return self.edited_lamination.model_copy(update={"slot": self.draft.obj})

    def read_fields(self):
        """Put the values typed by the user in the draft"""
        changes = [field.read() for field in self.float_fields.values()]
        if any(changes):
            self.draft_changed()

    def draft_changed(self):
        """Update the page and the lamination after an edit"""
        self.update_page()
        if self.find_problem() is None:
            self.put_in_lamination()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def update_page(self):
        """Show the state of the draft (fields, schematics, output)"""
        self.draft.needed = self.needed_fields(self.slot)
        for field in self.float_fields.values():
            field.is_missing_shown = self.is_missing_shown
            field.show_state()
        image = self.get_image()
        if image is not None:
            self.img_slot.setPixmap(QPixmap(pixmap_dict[image]))
        self.comp_output()
        problem = self.find_problem()
        if not self.is_missing_shown and any(draft.missing for draft in self.drafts):
            problem = self.error_message()
        self.out_problem.setText(problem or "")
        self.out_problem.setVisible(problem is not None)

    def get_out_widget(self):
        """Widget of the output, below the message"""
        return self.w_out

    def comp_output(self):
        """Update the output with the computed values"""
        self.w_out.comp_output()

    def find_problem(self):
        """Message of what is wrong in the draft (None if it is valid)"""
        problem = self.error_message()
        if problem is None:
            names = [name for draft in self.drafts for name in draft.missing]
            problem = missing_message(names)
        return problem or self.check(self.lamination)

    def error_message(self):
        """Message of the refused values (None if there is none)"""
        messages = [draft.error_message for draft in self.drafts]
        return "\n".join(message for message in messages if message) or None

    def problem(self):
        """Message of what is wrong in the page (None if it is valid), when the user wants
        to go on: the missing fields are shown from then on"""
        self.read_fields()  # Text being typed
        problem = self.find_problem()
        if problem is not None:
            self.is_missing_shown = True
            self.update_page()
        elif any(draft.is_edited for draft in self.drafts):  # Values set by the page
            self.put_in_lamination()
        return problem

    def apply_draft(self):
        """Put the draft in the lamination, even if it is not finished"""
        self.read_fields()
        if any(draft.is_edited for draft in self.drafts):
            self.put_in_lamination()

    def put_in_lamination(self):
        self.edited_lamination.slot = self.draft.result()
        for draft in self.drafts:
            draft.is_edited = False
        self.draftApplied.emit()

    @classmethod
    def check(cls, lam):
        """Check that the slot of a lamination is set and valid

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
            lam.slot.comp_surface(lam=lam)
            lam.slot.comp_surface_active(lam=lam)
        except Exception as error:
            return "Unable to compute the slot: " + str(error)
        return None

    @classmethod
    def check_design(cls, lam):
        """Design rules of the slot

        Raises
        ------
        SlotCheckError
            Slot not valid
        """
        lam.slot.check(lam=lam)


def empty_slot(page, Zs=None):
    """New slot for a page, with the fields to fill empty"""
    slot = page.slot_type()
    for name in page.all_fields() if issubclass(page, SlotPage) else ("Zs",):
        set_empty(slot, name)
    if Zs is not None:
        slot.Zs = Zs
    return slot


class ToothPage(SlotPage):
    """Page of a slot whose widths W1 and W2 can come from a constant tooth width W3"""

    cst_tooth_image = None
    cst_tooth_wedge_image = None

    def init_draft(self):
        slot = self.slot
        # Mode of the fields set (they can disagree in a file)
        if slot.W3 is not None and slot.W1 is None and slot.W2 is None:
            slot.is_cstt_tooth = True
        elif slot.W3 is None and slot.W1 is not None and slot.W2 is not None:
            slot.is_cstt_tooth = False
        self.clear_widths()

    def init_page(self):
        self.is_cst_tooth.setChecked(self.slot.is_cstt_tooth)
        self.enable_widths()
        self.is_cst_tooth.toggled.connect(self.set_is_cst_tooth)

    def clear_widths(self):
        """W1 and W2 are computed from W3 again (by the methods of the slot)"""
        if self.slot.is_cstt_tooth:
            self.slot.W1 = None
            self.slot.W2 = None

    def enable_widths(self):
        is_cst_tooth = self.slot.is_cstt_tooth
        self.lf_W1.setEnabled(not is_cst_tooth)
        self.lf_W2.setEnabled(not is_cst_tooth)
        self.lf_W3.setEnabled(is_cst_tooth)

    def set_is_cst_tooth(self, is_checked):
        """Signal to set the correct mode (constant tooth or slot) according to
        the checkbox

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
        self.clear_widths()
        super().draft_changed()

    def get_image(self):
        if not self.is_cst_tooth.isChecked():
            return super().get_image()
        if self.g_wedge.isChecked():
            return self.cst_tooth_wedge_image
        return self.cst_tooth_image

    @classmethod
    def needed_fields(cls, slot):
        unused = ("W1", "W2") if slot.is_cstt_tooth else ("W3",)
        return tuple(name for name in cls.all_fields() if name not in unused)

    @classmethod
    def check_design(cls, lam):
        if lam.slot.is_cstt_tooth:
            lam.slot._comp_W(lam=lam)
        super().check_design(lam)


class WedgeTypePage(SlotPage):
    """Page of a slot with two types of wedge"""

    wedge_type_image = None
    """Schematics with the wedge of type 1"""

    def init_page(self):
        self.c_wedge_type.clear()
        self.c_wedge_type.addItems(["Full opening", "Standard"])
        self.c_wedge_type.setCurrentIndex(self.slot.wedge_type)
        self.c_wedge_type.currentIndexChanged.connect(self.set_type_wedge)

    def set_wedge(self):
        if not self.g_wedge.isChecked():
            self.c_wedge_type.setCurrentIndex(0)
        super().set_wedge()

    def set_type_wedge(self, index):
        """Signal to update the type of the wedge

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
        if self.g_wedge.isChecked() and self.slot.wedge_type == 1:
            return self.wedge_type_image
        return super().get_image()
