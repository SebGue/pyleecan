"""Base of the pages to set a bore shape, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from math import isfinite

from pyleecan.gui.utils.draft import missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage
from pyleecan.gui.utils.spin_info import set_spin_info


class BorePage(DraftPage):
    """Page to set a bore shape."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        si_N: Any
        """Spin box of the .ui file"""
        in_N: Any
        """Label of a field of the .ui file"""
        w_out: Any
        """Widget of the .ui file"""

    # Information for bore combobox
    bore_name = None
    """Name of the bore shape in the combobox"""
    bore_type = None
    """Bore class of the page"""
    direct_fields = ("N", "alpha")
    """Fields set in the object of the machine, which the draft follows: always set (alpha by DBore)"""

    def __init__(self, lamination=None):
        """Initialize the GUI according to current lamination.

        Parameters
        ----------
        self : BorePage
            A BorePage widget
        lamination : Lamination
            current lamination to edit
        """
        self.edited_lamination: Any = lamination  # Possibly not finished
        bore = self.edited_lamination.bore
        if bore.N in (None, 0):
            bore.N = 2 * self.edited_lamination.get_pole_pair_number()
        if bore.alpha is None:
            bore.alpha = 0
        self.start(bore)

    @property
    def bore(self):
        """Bore being edited (draft)."""
        return self.draft.obj

    @classmethod
    def check(cls, lam):
        """Check that the bore of a lamination is set and valid.

        Parameters
        ----------
        lam: Lamination
            Lamination to check

        Returns
        -------
        error: str
            Error message (return None if no error)
        """
        missing = missing_message(missing_fields(lam.bore, (*cls.fields, "alpha")))
        if missing:
            return missing
        # Constraints
        try:
            lam.bore.get_bore_line(lam=lam)
            Rmin = lam.bore.comp_Rmin(lam=lam)
        except Exception as error:
            return str(error)
        if not isfinite(Rmin):
            return "Unable to compute the bore: no geometry with these values"
        return None

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return self.check(self.lamination)

    def comp_output(self):
        """Update the output with the computed values."""
        self.w_out.comp_output()

    def get_object(self):
        """Object of the machine."""
        return self.edited_lamination.bore

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.w_out

    def init_page(self):
        """Setup of the other widgets of the page."""
        set_spin_info(self.si_N, self.bore_type, "N", self.in_N)
        self.si_N.setValue(self.bore.N)
        self.si_N.editingFinished.connect(self.set_N)

    @property
    def lamination(self):
        """Lamination with the bore being edited (the output is computed on it)."""
        return self.edited_lamination.model_copy(update={"bore": self.bore})

    def set_N(self):
        """Signal to update the value of N according to the spinbox."""
        self.get_object().N = self.si_N.value()
        self.draft_changed()

    def set_object(self, obj):
        """Put the object in the machine."""
        self.edited_lamination.bore = obj
