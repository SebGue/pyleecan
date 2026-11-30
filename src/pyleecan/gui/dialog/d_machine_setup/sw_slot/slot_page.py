"""Base of the pages to set a slot, on a draft."""

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QLabel, QWidget

from pyleecan._core.errors import SlotCheckError
from pyleecan.gui.tools.draft import Draft, missing_fields, missing_message
from pyleecan.gui.tools.float_field import FloatField


class SlotPage(QWidget):
    """Page to set a slot

    The page edits a draft of the slot. The lamination gets it at each edit, when it is
    valid, and as it is (empty fields) when the user leaves the page or saves
    (``apply_draft``).
    """

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    # Information for Slot combobox, of each page
    slot_name = None
    slot_type = None
    fields = ()
    """Fields of the slot set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""

    def set_draft(self, lamination, units=None):
        """Start the edition of the slot of a lamination (after setupUi)

        Parameters
        ----------
        self : SlotPage
            A SlotPage widget
        lamination : Lamination
            Lamination to edit
        units : dict
            Unit of the widget of a field, when the class has several ones
        """
        self.edited_lamination = lamination
        self.draft = Draft(lamination.slot, self.all_fields())
        self.out_problem = QLabel(self)
        self.out_problem.setObjectName("out_problem")
        self.out_problem.setWordWrap(True)
        self.out_problem.setStyleSheet("QLabel { color: #d03030; }")
        layout = self.w_out.parentWidget().layout()
        layout.insertWidget(layout.indexOf(self.w_out), self.out_problem)
        self.float_fields = {}
        for name in self.fields:
            field = FloatField(
                self.draft,
                name,
                getattr(self, f"lf_{name}"),
                label=getattr(self, f"in_{name}", None),
                unit_label=getattr(self, f"unit_{name}", None),
                unit=(units or {}).get(name),
            )
            field.edit.editingFinished.connect(self.read_fields)
            self.float_fields[name] = field

    @classmethod
    def all_fields(cls):
        """Fields set by the user: the ones of the page, and Zs (SWSlot)"""
        return ("Zs", *cls.fields)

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
        """Show the state of the draft (fields, output)"""
        for field in self.float_fields.values():
            field.show_state()
        self.w_out.comp_output()
        problem = self.find_problem()
        self.out_problem.setText(problem or "")
        self.out_problem.setVisible(problem is not None)

    def find_problem(self):
        """Message of what is wrong in the draft (None if it is valid)"""
        return self.draft.problem or self.check(self.lamination)

    def problem(self):
        """Message of what is wrong in the page (None if it is valid)"""
        self.read_fields()  # Text being typed
        return self.find_problem()

    def apply_draft(self):
        """Put the draft in the lamination, even if it is not finished"""
        self.read_fields()
        if self.draft.is_edited:
            self.put_in_lamination()

    def put_in_lamination(self):
        self.edited_lamination.slot = self.draft.result()
        self.draft.is_edited = False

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
        missing = missing_message(missing_fields(lam.slot, cls.all_fields()))
        if missing:
            return missing
        # Constraints
        try:
            lam.slot.check(lam=lam)
        except SlotCheckError as error:
            return str(error)
        # Output
        try:
            yoke_height = lam.comp_height_yoke()
        except Exception as error:
            return "Unable to compute yoke height:" + str(error)
        if yoke_height <= 0:
            return "The slot height is greater than the lamination !"
        return None
