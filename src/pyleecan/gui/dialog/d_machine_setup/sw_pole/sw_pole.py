from __future__ import annotations

from typing import TYPE_CHECKING, Any

from numpy import pi
from PySide6.QtCore import Signal
from PySide6.QtWidgets import QMessageBox, QWidget

from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.slot.slot import Slot
from pyleecan.slot.slot_w29 import SlotW29
from pyleecan.slot.slot_w60 import SlotW60
from pyleecan.slot.slot_w61 import SlotW61
from pyleecan.slot.slot_w62 import SlotW62
from pyleecan.slot.slot_w63 import SlotW63
from pyleecan.gui.utils.set_plot_gui_icon import set_plot_gui_icon
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot60.pw_slot60 import PWSlot60
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot61.pw_slot61 import PWSlot61
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot62.pw_slot62 import PWSlot62
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot63.pw_slot63 import PWSlot63
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import empty_slot
from pyleecan.gui.dialog.d_machine_setup.sw_pole.ui_sw_pole import Ui_SWPole
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot29.pw_slot29 import PWSlot29

# List to convert index of combobox to slot type
INIT_INDEX = [SlotW60, SlotW61, SlotW62, SlotW63, SlotW29]
"""Pole classes of a wound rotor, in the order of the combobox"""
NAME_INDEX = [slot.__name__ for slot in INIT_INDEX]
"""Class names of the poles, in the order of the combobox"""
WIDGET_LIST = [PWSlot60, PWSlot61, PWSlot62, PWSlot63, PWSlot29]
"""Pages of the pole types, in the order of the combobox"""


class SWPole(Ui_SWPole, QWidget):
    """Step to set the lamination pole (for WRSM)"""

    if TYPE_CHECKING:
        # Page of the pole (of WIDGET_LIST), for the type checkers
        w_slot: Any
        """Page of the pole (of WIDGET_LIST)"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""
    # Information for DMachineSetup
    step_name = "Pole"
    """Name of the step in the navigation list"""

    def __init__(self, machine, material_dict, is_stator=False):
        """Initialize the GUI according to machine

        Parameters
        ----------
        self : SWPole
            A SWPole widget
        machine : Machine
            current machine to edit
        material_dict: dict
            Materials dictionary (library + machine)
        is_stator : bool
            To adapt the GUI to set either the stator or the rotor
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)

        # Saving arguments
        self.machine = machine
        self.material_dict = material_dict
        self.is_stator = is_stator
        self.test_err_msg = None  # To check the error messages in test

        self.b_help.hide()

        # Avoid erase all the parameters when navigating though the slots
        self.previous_slot = {
            SlotW60: None,
            SlotW61: None,
            SlotW62: None,
            SlotW63: None,
            SlotW29: None,
        }

        if self.is_stator:
            self.obj = machine.stator
        else:
            self.obj = machine.rotor

        # If the Slot is not set, initialize it with a SlotW60
        if self.obj.slot is None or type(self.obj.slot) not in INIT_INDEX:
            self.obj.slot = empty_slot(PWSlot60)

        # Avoid error when loading WRSM with wrong rotor slot
        if type(self.obj.slot) not in INIT_INDEX:
            self.obj.slot = empty_slot(PWSlot60)

        self.obj.slot.Zs = self.obj.winding.p * 2
        self.update_slot_text(self.obj.slot.Zs)

        # Set the correct index for the type checkbox
        index = NAME_INDEX.index(type(self.obj.slot).__name__)
        self.c_slot_type.setCurrentIndex(index)

        # Update the slot widget
        self.s_update_slot()

        # Connect the slot/signal
        self.c_slot_type.currentIndexChanged.connect(self.s_change_slot)
        self.b_plot.clicked.connect(self.s_plot)

    def problem(self):
        """Message of what is wrong in the pole being edited (None if it is valid)"""
        return self.w_slot.problem()

    def apply_draft(self):
        """Put the pole being edited in the lamination, even if it is not finished"""
        self.w_slot.apply_draft()

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup"""
        self.saveNeeded.emit()

    def set_slot_type(self, index):
        """Initialize self.obj with the slot corresponding to index

        Parameters
        ----------
        self : SWPole
            A SWPole object
        index : int
            Index of the selected slot type in the list
        """

        # Save the slot
        self.apply_draft()
        self.previous_slot[type(self.obj.slot)] = self.obj.slot

        # Call the corresponding constructor
        Zs = self.obj.slot.Zs
        if self.previous_slot[INIT_INDEX[index]] is None:
            # No previous slot of this type
            self.obj.slot = empty_slot(WIDGET_LIST[index], Zs)
        else:  # Load the previous slot of this type
            self.obj.slot = self.previous_slot[INIT_INDEX[index]]

        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def update_slot_text(self, Zs):
        """Update in_Zs and out_slot_pitch with the correct value

        Parameters
        ----------
        self : SWPole
            A SWPole object
        Zs : int
            The current value of Zs
        """
        sp_txt = self.tr("Slot pitch: 360 / Zs = ")
        self.in_Zs.setText("Zs: 2*p = " + str(Zs))

        if Zs in [None, 0]:
            self.out_Slot_pitch.setText(sp_txt + "?")
        else:
            Slot_pitch = 360.0 / Zs
            Slot_pitch_rad = Slot_pitch * pi / 180

            self.out_Slot_pitch.setText(
                sp_txt
                + "%.4g" % (Slot_pitch)
                + " [°] ("
                + "%.4g" % (Slot_pitch_rad)
                + " [rad])"
            )

    def s_update_slot(self):
        """Update the slot widget

        Parameters
        ----------
        self : SWPole
            a SWPole object
        """

        # Regenerate the pages with the new values
        self.w_slot.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_slot.deleteLater()
        self.w_slot = WIDGET_LIST[self.c_slot_type.currentIndex()](
            self.obj, material_dict=self.material_dict
        )
        self.w_slot.saveNeeded.connect(self.emit_save)
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_slot)
        self.main_layout.insertWidget(1, self.w_slot)

    def s_change_slot(self, index):
        """Signal to update the interface and show a specific page

        Parameters
        ----------
        self : SWPole
            a SWPole object
        index : int
            Index of w_page_stack to show
        """
        # Current slot is removed and replaced by the new one
        self.set_slot_type(index)
        self.s_update_slot()

    def s_plot(self):
        """Try to plot the lamination

        Parameters
        ----------
        self : SWPole
            A SWPole object
        """
        # We have to make sure the slot is right before trying to plot it
        error = self.problem() or self.check(self.obj)

        if error:  # Error => Display it
            self.test_err_msg = error
            QMessageBox().critical(self, self.tr("Error"), self.test_err_msg)
        else:  # No error => Plot the lamination
            self.obj.plot(machine=self.machine)
            set_plot_gui_icon()

    @staticmethod
    def check(lam):
        """Check that the current machine have all the needed field set

        Parameters
        ----------
        lam : Lamination
            Lamination to check

        Returns
        -------
        error: str
            Error message (return None if no error)

        """

        # Call the check method of the slot (every slot type have a
        # different check method)
        try:
            index = INIT_INDEX.index(type(lam.slot))
            return WIDGET_LIST[index].check(lam)
        except Exception as e:
            return str(e)
