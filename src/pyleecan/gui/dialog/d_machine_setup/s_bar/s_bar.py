"""Step to setup the Rotor Bar for SCIM machine."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtWidgets import QListView

from pyleecan._core.incomplete import set_empty
from pyleecan.gui.dialog.d_machine_setup.s_bar.ui_s_bar import Ui_SBar
from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.cond_page import empty_cond
from pyleecan.gui.utils.draft import Draft, missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage
from pyleecan.gui.utils.log_error import log_error
from pyleecan.gui.utils.set_plot_gui_icon import set_plot_gui_icon
from pyleecan.gui.utils.spin_info import set_help
from pyleecan.machine.lam_squirrel_cage import LamSquirrelCage
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type21.p_cond_type21 import PCondType21
from pyleecan.gui.dialog.d_machine_setup.s_bar.p_cond_type22.p_cond_type22 import PCondType22

# Information to fill the conductor type combobox
WIDGET_LIST = [PCondType21, PCondType22]
"""Pages of the bar types (conductors of a squirrel cage), in the order of the combobox"""
INIT_INDEX = [wid.cond_type for wid in WIDGET_LIST]
"""Conductor classes of the bars, in the order of the combobox"""
COND_NAME = [wid.cond_name for wid in WIDGET_LIST]
"""Names of the bar types shown in the combobox"""


class SBar(Ui_SBar, DraftPage):
    """Step to setup the Rotor Bar for SCIM machine."""

    if TYPE_CHECKING:
        # Page of the conductor (of WIDGET_LIST), for the type checkers
        w_bar: Any
        """Page of the bar (of WIDGET_LIST)"""

    # Information for the DMachineSetup nav
    step_name = "Bar"
    """Name of the step in the navigation list"""
    fields = ("Hscr", "Lscr")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    direct_fields = ("ring_mat",)
    """Fields set in the object of the machine, which the draft follows (materials)"""

    def __init__(self, machine, material_dict, is_stator=False):
        """Initialize the widget according to machine.

        Parameters
        ----------
        self : SBar
            A SBar widget
        machine : Machine
            current machine to edit
        material_dict: dict
            Materials dictionary (library + machine)
        is_stator : bool
            To adapt the GUI to set either the stator or the rotor
        """
        # Saving arguments
        self.machine = machine
        self.material_dict = material_dict
        self.is_stator = is_stator

        # Update winding
        winding = machine.rotor.winding
        if winding.qs is None and machine.rotor.slot.Zs is not None:
            winding.qs = machine.rotor.slot.Zs
        if winding.Npcp is None:
            winding.Npcp = 1
        if winding.Ntcoil is None:
            winding.Ntcoil = 1

        self.start(machine.rotor)

    def apply_draft(self):
        """Put the drafts of the page and of the bar in the machine."""
        super().apply_draft()
        self.w_bar.apply_draft()

    @classmethod
    def check(cls, lamination):
        """Check that the current machine have all the needed field set.

        Parameters
        ----------
        lamination : Lamination
            Lamination to check

        Returns
        -------
        error : str
            Error message (return None if no error)
        """

        try:
            missing = missing_fields(lamination, cls.fields)
            missing += missing_fields(lamination.winding, ["Lewout"])
            if missing:
                return missing_message(missing)
            if lamination.ring_mat is None or lamination.ring_mat.name is None:
                return "You must set the ring material !"
            conductor = lamination.winding.conductor
            if type(conductor) not in INIT_INDEX:
                return "You must set the bar !"
            return WIDGET_LIST[INIT_INDEX.index(type(conductor))].check_cond(conductor)
        except Exception as e:
            return str(e)

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        if self.machine.rotor.ring_mat is None:
            return "You must set the ring material !"
        return None

    def get_object(self):
        """Object of the machine."""
        return self.machine.rotor

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.g_bar

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        self.winding_draft = Draft(self.machine.rotor.winding, ("Lewout",))
        self.drafts.append(self.winding_draft)

    def init_page(self):
        """Setup of the other widgets of the page."""
        self.add_field(
            self.winding_draft,
            "Lewout",
            label=self.in_Lewout,
            unit_label=self.unit_Lewout,
        )
        # Set materials
        self.w_mat_scr.def_mat = "Copper1"
        self.w_mat_scr.setText("Ring material")
        set_help(LamSquirrelCage, "ring_mat", self.w_mat_scr)
        self.w_mat_scr.update_widget(
            self.machine.rotor,
            "ring_mat",
            self.material_dict,
            machine=self.machine,
        )
        self.w_mat_scr.saveNeeded.connect(self.draft_changed)

        # Fill the combobox
        listView = QListView(self.c_bar_type)
        self.c_bar_type.clear()
        self.c_bar_type.setView(listView)
        for cond in COND_NAME:
            self.c_bar_type.addItem(cond)
        # Initialize the needed conductor page
        conductor = self.machine.rotor.winding.conductor
        index = 0  # Default conductor
        if type(conductor) in INIT_INDEX:
            index = INIT_INDEX.index(type(conductor))
            self.c_bar_type.setCurrentIndex(index)
        self.show_bar(index)

        # Connect the signal/slot
        self.c_bar_type.currentIndexChanged.connect(self.s_set_bar_type)
        self.b_plot.clicked.connect(self.s_plot)

    def problem(self):
        """Message of what is wrong in the page or in the bar (None: valid)."""
        problem = super().problem()
        bar_problem = self.w_bar.problem()  # Always: to show its errors
        return problem or bar_problem

    def s_plot(self):
        """Try to plot the machine.

        Parameters
        ----------
        self : SBar
            A SBar object
        """
        self.machine.plot()
        set_plot_gui_icon()

    def s_set_bar_type(self, index):
        """Setup the Gui for the selected conductor type.

        Parameters
        ----------
        self : SBar
            A SBar object
        index : int
            Index of the selected conductor type
        """
        try:
            # Initialize the new widget and conductor
            self.machine.rotor.winding.conductor = empty_cond(WIDGET_LIST[index])
            self.show_bar(index)
            # Notify the machine GUI that the machine has changed
            self.saveNeeded.emit()
        except Exception as e:
            log_error(self, "Error while selecting bar type:\n" + str(e))

    def set_object(self, obj):
        """Values of the rotor set by the page."""
        rotor = self.machine.rotor
        for target, source, name in (
            (rotor, obj, "Hscr"),
            (rotor, obj, "Lscr"),
            (rotor.winding, self.winding_draft.obj, "Lewout"),
        ):
            value = getattr(source, name)
            if value is None:
                set_empty(target, name)
            else:
                setattr(target, name, value)

    def show_bar(self, index):
        """Show the page of a conductor."""
        layout = self.g_bar.layout()
        assert layout is not None  # set by the ui file
        layout.removeWidget(self.w_bar)
        self.w_bar.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_bar.deleteLater()
        self.w_bar = WIDGET_LIST[index](self.machine, self.material_dict)
        self.w_bar.saveNeeded.connect(self.saveNeeded)
        layout.addWidget(self.w_bar)
