"""Widget to Setup a slot."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QListView, QWidget

from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot10.pm_slot10 import PMSlot10
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot11.pm_slot11 import PMSlot11
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot12.pm_slot12 import PMSlot12
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot13.pm_slot13 import PMSlot13
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot14.pm_slot14 import PMSlot14
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot15.pm_slot15 import PMSlot15
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot16.pm_slot16 import PMSlot16
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot17.pm_slot17 import PMSlot17
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot18.pm_slot18 import PMSlot18
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot19.pm_slot19 import PMSlot19
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import empty_slot
from pyleecan.gui.dialog.d_machine_setup.sm_slot.w_slot_mag.ui_w_slot_mag import Ui_WSlotMag

# List to convert index of combobox to slot type
WIDGET_LIST = [
    PMSlot10,
    PMSlot11,
    PMSlot12,
    PMSlot13,
    PMSlot14,
    PMSlot15,
    PMSlot16,
    PMSlot17,
    PMSlot18,
    PMSlot19,
]
"""Pages of the magnet slot types, in the order of the combobox"""
INIT_INDEX = [wid.slot_type for wid in WIDGET_LIST]
"""Slot classes, in the order of the combobox"""
SLOT_NAME = [wid.slot_name for wid in WIDGET_LIST]
"""Names of the slot types shown in the combobox"""


class WSlotMag(Ui_WSlotMag, QWidget):
    """Widget to Setup a slot."""

    if TYPE_CHECKING:
        # Page of the slot (of WIDGET_LIST), for the type checkers
        w_slot: Any
        """Page of the slot (of WIDGET_LIST)"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""
    # Signal to SMSLotMag to know that a slot has changed
    typeSlotShanged = Signal()
    """Signal to SMSlot: the slot type changed"""

    def __init__(self, lam, material_dict, machine=None):
        """Initialize the GUI according to lamination.

        Parameters
        ----------
        self : WSlotMag
            A WSlotMag object
        lam : LamSlotMag
            the lamination to edit
        material_dict: dict
            Materials dictionary (library + machine)
        machine : Machine
            Machine holding the lamination (for the material library)
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)

        self.is_stator = False
        self.lam = lam
        self.material_dict = material_dict
        self.machine = machine
        self.wid_list = WIDGET_LIST

        # Fill the combobox with the available slots
        listView = QListView(self.c_slot_type)
        self.c_slot_type.clear()
        self.c_slot_type.setView(listView)
        for slot in SLOT_NAME:
            self.c_slot_type.addItem(slot)
        # Avoid erase all the parameters when navigating though the slots
        self.previous_slot = dict()
        for slot_type in INIT_INDEX:
            self.previous_slot[slot_type] = None

        # Set the correct index for the type checkbox and display the object
        index = INIT_INDEX.index(type(self.lam.slot))
        self.c_slot_type.setCurrentIndex(index)

        # Regenerate the pages with the new values
        self.w_slot.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_slot.deleteLater()
        self.w_slot = self.wid_list[self.c_slot_type.currentIndex()](
            lamination=self.lam,
            material_dict=self.material_dict,
            machine=self.machine,
        )
        self.connect_slot()
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_slot)
        self.main_layout.insertWidget(1, self.w_slot)

        # Connect the slot
        self.c_slot_type.currentIndexChanged.connect(self.s_change_slot)

    def apply_draft(self):
        """Put the slot being edited in the lamination, even if it is not finished."""
        self.w_slot.apply_draft()

    def connect_slot(self):
        """Connect the signals of the page."""
        self.w_slot.saveNeeded.connect(self.emit_save)
        # Notify SMSlot that the slot changed
        self.w_slot.draftApplied.connect(self.typeSlotShanged)

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup."""
        self.saveNeeded.emit()

    def problem(self):
        """Message of what is wrong in the slot being edited (None if it is valid)."""
        return self.w_slot.problem()

    def s_change_slot(self, index):
        """Signal to update the slot object and widget.

        Parameters
        ----------
        self : WSlotMag
            A WSlotMag object
        index : int
            Current index of the combobox
        """
        # Current slot is removed and replaced by the new one
        self.set_slot_type(index)
        self.s_update_slot()

    def s_update_slot(self):
        """Update the slot widget.

        Parameters
        ----------
        self : WSlotMag
            A WSlotMag object
        """

        # Regenerate the pages with the new values
        self.w_slot.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_slot.deleteLater()
        self.w_slot = WIDGET_LIST[self.c_slot_type.currentIndex()](
            lamination=self.lam,
            material_dict=self.material_dict,
            machine=self.machine,
        )
        self.connect_slot()
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_slot)
        self.main_layout.insertWidget(2, self.w_slot)

    def set_slot_type(self, c_index):
        """Initialize self.lam with the slot corresponding to index.

        Parameters
        ----------
        self : WSlotMag
            A WSlotMag object
        c_index : int
            Index of the selected slot in the combobox
        """

        # Save the slot
        self.w_slot.apply_draft()
        self.previous_slot[type(self.lam.slot)] = self.lam.slot

        # Call the corresponding constructor
        Zs = self.lam.slot.Zs
        if self.previous_slot[INIT_INDEX[c_index]] is None:
            # No previous slot of this type
            self.lam.slot = empty_slot(WIDGET_LIST[c_index], Zs)
        else:  # Load the previous slot of this type
            self.lam.slot = self.previous_slot[INIT_INDEX[c_index]]

        # Notify SMSlot that the slot changed
        self.typeSlotShanged.emit()

        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()
