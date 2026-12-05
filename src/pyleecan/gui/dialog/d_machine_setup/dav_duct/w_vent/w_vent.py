"""Widget to setup a Ventilation in the list."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from numpy import pi
from PySide6.QtCore import Signal
from PySide6.QtWidgets import QWidget

from pyleecan.gui.utils.log_error import log_error
from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_circ.p_vent_circ import PVentCirc
from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_polar.p_vent_polar import PVentPolar
from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_trap.p_vent_trap import PVentTrap
from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_ud.p_vent_ud import PVentUD
from pyleecan.gui.dialog.d_machine_setup.dav_duct.vent_page import VentPage
from pyleecan.gui.dialog.d_machine_setup.dav_duct.w_vent.ui_w_vent import Ui_WVent
from pyleecan.gui.utils.draft import empty_object
from pyleecan.gui.utils.spin_info import set_help
from pyleecan.slot.hole import Hole

# List to convert index of combobox to slot type
PAGE_INDEX = [PVentCirc, PVentTrap, PVentPolar, PVentUD]
"""Pages of the ventilation duct shapes, in the order of the combobox"""
INIT_INDEX = [wid.hole_type for wid in PAGE_INDEX]
"""Ventilation duct classes, in the order of the combobox"""
HOLE_NAME = [wid.hole_name for wid in PAGE_INDEX]
"""Names of the ventilation duct shapes shown in the combobox"""


class WVent(Ui_WVent, QWidget):
    """Widget to setup a Ventilation in the list."""

    if TYPE_CHECKING:
        # Page of the ventilation (of PAGE_INDEX), for the type checkers
        w_vent: Any
        """Page of the ventilation duct (of PAGE_INDEX)"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""

    def __init__(self, lam, index):
        """Initialize the widget according the current lamination.

        Parameters
        ----------
        self : WVent
            A WVent widget
        lam : Lamination
            current lamination to edit
        index : int
            Index of the ventilation in the list to update
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)
        self.lf_Alpha0.validator().setBottom(0)
        self.lf_Alpha0.validator().setTop(6.29)
        set_help(Hole, "Alpha0", self.in_Alpha0, self.lf_Alpha0)
        self.obj = lam
        self.index = index
        self.is_test = False  # To skip show fig in tests

        # Fill the combobox with the available slot
        self.c_vent_type.clear()
        for hole in HOLE_NAME:
            self.c_vent_type.addItem(hole)
        # Avoid erase all the parameters when navigating though the vents
        self.previous_vent = dict()
        for vent_type in INIT_INDEX:
            self.previous_vent[vent_type] = None

        self.c_vent_type.setCurrentIndex(INIT_INDEX.index(type(lam.axial_vent[index])))
        # Regenerate the pages with the new values
        self.w_vent.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_vent.deleteLater()
        self.w_vent = PAGE_INDEX[self.c_vent_type.currentIndex()](
            lam=lam, vent=lam.axial_vent[index]
        )
        # Alpha0 setup
        if lam.axial_vent[index].Alpha0 is None:
            lam.axial_vent[index].Alpha0 = 0
        self.lf_Alpha0.setValue(lam.axial_vent[index].Alpha0)  # Default unit is [rad]
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_vent)
        self.main_layout.insertWidget(1, self.w_vent)

        # Connect the slot/signel
        self.c_vent_type.currentIndexChanged.connect(self.set_vent_type)
        self.lf_Alpha0.editingFinished.connect(self.set_Alpha0)
        self.c_Alpha0_unit.currentIndexChanged.connect(self.set_Alpha0_unit)

    def apply_draft(self):
        """Put the ventilation being edited in the lamination, even if it is not finished."""
        if isinstance(self.w_vent, VentPage):
            self.w_vent.apply_draft()

    def check(self):
        """Check that the current machine have all the needed field set.

        Parameters
        ----------
        self : WVent
            A WVent object

        Returns
        -------
        error : str
            Error message (return None if no error)
        """

        return self.w_vent.check()

    def get_index(self):
        """Index of the ventilation being edited (the ones before it can be removed)."""
        vent = self.w_vent.vent
        if isinstance(self.w_vent, VentPage):
            vent = self.w_vent.edited_vent
        return next(ii for ii, item in enumerate(self.obj.axial_vent) if item is vent)

    def set_Alpha0(self):
        """Signal to update the value of Alpha0 according to the line edit.

        Parameters
        ----------
        self : WVent
            A WVent object
        """
        self.set_vent_Alpha0(self.obj.axial_vent[self.get_index()])
        if isinstance(self.w_vent, VentPage):
            self.w_vent.draft_changed()
        else:  # Update lamination plot for UD
            self.w_vent.update_graph()

    def set_Alpha0_unit(self):
        """Change current unit of Alpha0."""
        if self.c_Alpha0_unit.currentText() == "[rad]":
            self.lf_Alpha0.validator().setTop(6.29)
        else:
            self.lf_Alpha0.validator().setTop(360)
        self.set_Alpha0()

    def set_vent_Alpha0(self, vent):
        """Angle of the widget, in its unit, for a ventilation."""
        if self.lf_Alpha0.value() is None:
            vent.Alpha0 = 0
        elif self.c_Alpha0_unit.currentText() == "[rad]":
            vent.Alpha0 = self.lf_Alpha0.value()
        else:
            vent.Alpha0 = self.lf_Alpha0.value() * pi / 180

    def set_vent_type(self, c_index):
        """Initialize self.obj with the vent corresponding to index.

        Parameters
        ----------
        self : WVent
            A WVent object
        c_index : index
            Index of the selected vent type in the combobox
        """
        try:
            # Save the vent
            self.apply_draft()
            self.index = self.get_index()
            vent = self.obj.axial_vent[self.index]
            self.previous_vent[type(vent)] = vent

            # Call the corresponding constructor
            if self.previous_vent[INIT_INDEX[c_index]] is None:
                # No previous vent of this type
                page = PAGE_INDEX[c_index]
                names = (*getattr(page, "fields", ()), "Zh")  # No default value
                self.obj.axial_vent[self.index] = empty_object(page.hole_type, names)
            else:  # Load the previous vent of this type
                self.obj.axial_vent[self.index] = self.previous_vent[
                    INIT_INDEX[c_index]
                ]

            self.set_vent_Alpha0(self.obj.axial_vent[self.index])
            # Update the GUI
            self.w_vent.hide()  # Deleted by Qt (no garbage collection crash)
            self.w_vent.deleteLater()
            self.w_vent = PAGE_INDEX[c_index](
                lam=self.obj, vent=self.obj.axial_vent[self.index]
            )
            # Refresh the GUI
            self.main_layout.removeWidget(self.w_vent)
            self.main_layout.insertWidget(1, self.w_vent)

            # Notify the machine GUI that the machine has changed
            self.saveNeeded.emit()
        except Exception as e:
            log_error(
                self,
                "Error while opening corresponding cooling duct widget:\n" + str(e),
            )
