"""Base of the pages to set a ventilation, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan.gui.utils.draft import missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage
from pyleecan.gui.utils.spin_info import set_spin_info


class VentPage(DraftPage):
    """Page to set a ventilation."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        si_Zh: Any
        """Spin box of the .ui file"""
        in_Zh: Any
        """Label of a field of the .ui file"""
        w_out: Any
        """Widget of the .ui file"""

    # Information for Hole combobox
    hole_name = None
    """Name of the hole in the combobox"""
    hole_type = None
    """Hole class of the page"""
    direct_fields = ("Zh", "Alpha0")
    """Fields set in the object of the machine, which the draft follows: always set (Alpha0 by WVent)"""

    def __init__(self, lam=None, vent=None):
        """Initialize the widget according the current lamination.

        Parameters
        ----------
        self : VentPage
            A VentPage widget
        lam : Lamination
            current lamination to edit
        vent : Hole
            current ventilation to edit
        """
        self.edited_lam: Any = lam  # Possibly not finished
        self.edited_vent: Any = vent
        if self.edited_vent.Zh is None:
            self.edited_vent.Zh = 8
        if self.edited_vent.Alpha0 is None:
            self.edited_vent.Alpha0 = 0
        self.start(vent)

    def check(self):
        """Message of what is wrong in the ventilation (None if it is valid), when the user
        wants to go on."""
        return self.problem()

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return missing_message(missing_fields(self.vent, self.fields))

    def comp_output(self):
        """Update the output with the computed values."""
        self.w_out.comp_output()

    def get_object(self):
        """Object of the machine."""
        return self.edited_vent

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.w_out

    def init_page(self):
        """Setup of the other widgets of the page."""
        set_spin_info(self.si_Zh, self.hole_type, "Zh", self.in_Zh)
        self.si_Zh.setValue(self.vent.Zh)
        self.si_Zh.valueChanged.connect(self.set_Zh)

    @property
    def lam(self):
        """Lamination with the ventilation being edited (the output is computed on it)."""
        vents = [
            self.vent if vent is self.edited_vent else vent
            for vent in self.edited_lam.axial_vent
        ]
        return self.edited_lam.model_copy(update={"axial_vent": vents})

    def set_object(self, obj):
        """Replace the ventilation of the lamination."""
        for ii, vent in enumerate(self.edited_lam.axial_vent):
            if vent is self.edited_vent:
                self.edited_lam.axial_vent[ii] = obj
                self.edited_vent = obj
                return

    def set_Zh(self):
        """Signal to update the value of Zh according to the spinbox."""
        self.edited_vent.Zh = self.si_Zh.value()
        self.draft_changed()

    @property
    def vent(self):
        """Ventilation being edited (draft)."""
        return self.draft.obj
