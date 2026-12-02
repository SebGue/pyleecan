"""Base of the pages editing a draft of an object."""

from __future__ import annotations

from functools import partial
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QLabel, QListView, QWidget

from pyleecan.gui import gui_option
from pyleecan.gui.resources import pixmap_dict
from pyleecan.gui.utils.draft import Draft, missing_message
from pyleecan.gui.utils.float_field import FloatField


class DraftPage(QWidget):
    """Page editing a draft of an object

    The machine gets the object at each edit, when it is valid, and as it is (empty
    fields) when the user leaves the page or saves (``apply_draft``), and
    ``draftApplied`` is emitted.

    A page is a class ``(Ui_X, DraftPage)``, with the attributes below.
    """

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""
    # The machine has a new object
    draftApplied = Signal()
    """Signal: the machine has a new object"""
    fields: tuple = ()
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: dict = {}
    """Units of the fields having a combobox to choose it (widget c_X_unit); the field
    X_is_rad is set as well, if the class has it"""
    image_widget = "img_slot"
    """Widget showing the schematics"""
    direct_fields: tuple = ()
    """Fields set in the object of the machine, which the draft follows: the materials
    (the library dialog replaces them in the machine)"""
    mat_widgets: tuple = ()
    """Widgets of these materials"""
    image = None
    """Schematics (None: the one of the .ui file)"""

    if TYPE_CHECKING:
        # Method of the .ui file, for the type checkers (not defined at runtime)
        def setupUi(self, widget: Any, /) -> None: ...

    def start(self, obj):
        """Start the edition of an object

        Parameters
        ----------
        self : DraftPage
            A DraftPage widget
        obj : PyleecanModel
            Object to edit
        """
        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)
        self.is_missing_shown = False  # Until the first try to leave the page
        self.draft = Draft(obj, self.all_fields())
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
        self.init_page()
        self.update_page()

    # For the pages

    def init_draft(self):
        """Values of the draft to set before the page shows them"""

    def init_page(self):
        """Setup of the other widgets of a page"""

    def get_out_widget(self):
        """Widget of the output, below the message"""
        raise NotImplementedError

    def comp_output(self):
        """Update the output with the computed values"""

    def check_draft(self):
        """Message of what is wrong in the draft, when its fields are set (None: valid)"""

    def get_object(self):
        """Object of the machine"""
        raise NotImplementedError

    def set_object(self, obj):
        """Put the object in the machine"""
        raise NotImplementedError

    @classmethod
    def all_fields(cls):
        """Fields set by the user"""
        return cls.fields

    @classmethod
    def needed_fields(cls, obj):
        """Fields to fill, which can depend on the value of others"""
        return cls.all_fields()

    def page_needed(self):
        """Fields to fill, according to the widgets too"""
        return self.needed_fields(self.draft.obj)

    def get_image(self):
        """Name of the schematics to show"""
        return self.image

    # Fields

    def init_field(self, name):
        """Link the widgets of a field to the draft"""
        unit = None
        if name in self.unit_combos:
            units = self.unit_combos[name]
            is_rad = getattr(self.draft.obj, f"{name}_is_rad", False)
            unit = "rad" if is_rad else units[0]
            combo = getattr(self, f"c_{name}_unit")
            combo.setView(QListView(combo))
            if "m" in units:  # Unit chosen by the user
                combo.clear()
                names = {"m": gui_option.unit.get_m_name(), "rad": "rad", "deg": "°"}
                combo.addItems([f"[{names[key]}]" for key in units])
            combo.setCurrentIndex(units.index(unit))
            combo.currentIndexChanged.connect(partial(self.set_unit, name))
        self.add_field(
            self.draft,
            name,
            label=getattr(self, f"in_{name}", None),
            unit_label=getattr(self, f"unit_{name}", None),
            unit=unit,
        )

    def add_field(self, draft, name, widget=None, **kwargs):
        """Link the widget lf_X to a field of a draft (X: widget, or the field)"""
        widget = widget or name
        field = FloatField(draft, name, getattr(self, f"lf_{widget}"), **kwargs)
        field.edit.editingFinished.connect(self.read_fields)
        self.float_fields[widget] = field

    def set_unit(self, name, index):
        """Signal to update the unit of a field according to its combobox

        Parameters
        ----------
        self : DraftPage
            A DraftPage object
        name : str
            Name of the field
        index : int
            Current index of the combobox
        """
        unit = self.unit_combos[name][index]
        if f"{name}_is_rad" in type(self.draft.obj).model_fields:
            self.draft.set(f"{name}_is_rad", unit != "m")
        field = self.float_fields[name]
        field.edit.unit = unit
        field.read(force=True)  # Same text, other value
        self.draft_changed()

    def read_fields(self):
        """Put the values typed by the user in the draft"""
        changes = [field.read() for field in self.float_fields.values()]
        if any(changes):
            self.draft_changed()

    # Edition

    def draft_changed(self):
        """Update the page and the machine after an edit"""
        self.update_page()
        if self.find_problem() is None:
            self.put_draft()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def update_page(self):
        """Show the state of the draft (fields, schematics, output)"""
        self.sync_direct()
        self.draft.needed = self.page_needed()
        for field in self.float_fields.values():
            field.is_missing_shown = self.is_missing_shown
            field.show_state()
        image = self.get_image()
        if image is not None:
            getattr(self, self.image_widget).setPixmap(QPixmap(pixmap_dict[image]))
        self.comp_output()
        problem = self.find_problem()
        if not self.is_missing_shown and any(draft.missing for draft in self.drafts):
            problem = self.error_message()
        self.out_problem.setText(problem or "")
        self.out_problem.setVisible(problem is not None)

    def sync_direct(self):
        """Values of the fields which are not set by the draft"""
        obj = self.get_object()
        for name in self.direct_fields:
            self.draft.obj.__dict__[name] = getattr(obj, name)  # Possibly empty

    def find_problem(self):
        """Message of what is wrong in the draft (None if it is valid)"""
        self.sync_direct()
        problem = self.error_message()
        if problem is None:
            names = [
                draft.labels.get(name, name)
                for draft in self.drafts
                for name in draft.missing
            ]
            problem = missing_message(names)
        return problem or self.check_draft()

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
            self.put_draft()
        return problem

    def apply_draft(self):
        """Put the draft in the machine, even if it is not finished"""
        self.read_fields()
        if any(draft.is_edited for draft in self.drafts):
            self.put_draft()

    def put_draft(self):
        """Put the draft in the machine"""
        self.sync_direct()
        self.set_object(self.draft.result())
        for widget in self.mat_widgets:
            widget.obj = self.get_object()
        for draft in self.drafts:
            draft.is_edited = False
        self.draftApplied.emit()
