"""Base of the pages to set a bar, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.cond_page import empty_cond
from pyleecan.gui.utils.draft import missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage


class BarPage(DraftPage):
    """Page to set the bar of a squirrel cage."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        w_mat: Any
        """Widget of the .ui file"""
        w_out: Any
        """Widget of the .ui file"""

    # Information for SBar combobox
    cond_type: Any = None
    """Conductor class of the page"""
    cond_name = None
    """Name of the conductor in the combobox"""
    direct_fields = ("cond_mat",)
    """Fields set in the object of the machine, which the draft follows (materials)"""

    def __init__(self, machine=None, material_dict=None):
        """Initialize the page according to the machine.

        Parameters
        ----------
        self : BarPage
            A BarPage widget
        machine : Machine
            current machine to edit
        material_dict: dict
            Materials dictionary (library + machine)
        """
        self.machine: Any = machine  # Possibly not finished
        self.material_dict = material_dict
        winding = self.machine.rotor.winding
        if not isinstance(winding.conductor, self.cond_type):
            winding.conductor = empty_cond(type(self))
        winding.conductor.ins_mat = None  # No insulation for Bar
        self.start(winding.conductor)

    @classmethod
    def check_cond(cls, cond):
        """Message of what is wrong in a bar (None if it is valid)."""
        missing = missing_message(missing_fields(cond, cls.fields))
        if missing is None and cond.cond_mat is None:
            return "You must set the bar material !"
        return missing

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return self.check_cond(self.draft.obj)

    def comp_output(self):
        """Update the output with the computed values."""
        self.w_out.comp_output()

    def get_object(self):
        """Object of the machine."""
        return self.machine.rotor.winding.conductor

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.w_out

    def init_page(self):
        """Setup of the other widgets of the page."""
        self.mat_widgets = (self.w_mat,)
        self.w_mat.def_mat = "Copper1"
        self.w_mat.is_hide_button = True
        self.w_mat.setText("Bar material")
        self.w_mat.update_widget(
            self.get_object(), "cond_mat", self.material_dict, machine=self.machine
        )
        self.w_mat.saveNeeded.connect(self.draft_changed)

    @property
    def lam(self):
        """Rotor with the bar being edited (the output is computed on it)."""
        rotor = self.machine.rotor
        winding = rotor.winding.model_copy(update={"conductor": self.draft.obj})
        return rotor.model_copy(update={"winding": winding})

    def set_object(self, obj):
        """Put the object in the machine."""
        self.machine.rotor.winding.conductor = obj
