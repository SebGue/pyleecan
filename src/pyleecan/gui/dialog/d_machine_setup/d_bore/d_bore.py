"""Step to set the bore with winding."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from logging import getLogger

from numpy import pi
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QDialog, QMessageBox

from pyleecan.machine.bore import Bore
from pyleecan.machine.bore_flower import BoreFlower
from pyleecan.gui.utils.draft import empty_object
from pyleecan.gui.utils.spin_info import set_help
from pyleecan.gui.utils.log_error import log_error
from pyleecan.gui.utils.set_plot_gui_icon import set_plot_gui_icon
from pyleecan.gui.dialog.d_machine_setup.d_bore.p_bore_flower.p_bore_flower import PBoreFlower
from pyleecan.gui.dialog.d_machine_setup.d_bore.p_bore_sine_pole.p_bore_sine_pole import PBoreSinePole
from pyleecan.gui.dialog.d_machine_setup.d_bore.ui_d_bore import Ui_DBore
from pyleecan._core.config.loggers import GUI_LOG_NAME

# List to convert index of combobox to bore type
WIDGET_LIST = [
    PBoreFlower,
    PBoreSinePole,
]
"""Pages of the bore shapes, in the order of the combobox"""
INIT_INDEX: list[Any] = [wid.bore_type for wid in WIDGET_LIST]
"""Bore classes, in the order of the combobox"""
BORE_NAME = [wid.bore_name for wid in WIDGET_LIST]
"""Names of the bore shapes shown in the combobox"""


class DBore(Ui_DBore, QDialog):
    """Step to set the bore with winding."""

    if TYPE_CHECKING:
        # Page of the bore (of WIDGET_LIST), for the type checkers
        w_bore: Any
        """Page of the bore (of WIDGET_LIST)"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""

    def __init__(self, lam):
        """Initialize the GUI according to machine.

        Parameters
        ----------
        self : DBore
            A DBore widget
        lam : Lamination
            current lamination to edit
        """

        # Build the interface according to the .ui file
        QDialog.__init__(self)
        self.setWindowFlag(Qt.WindowType.WindowMinimizeButtonHint, True)
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.setupUi(self)

        # Saving arguments
        self.obj = lam  # Current object backup
        self.lam = lam.model_copy(deep=True)  # Copy to edit

        self.b_help.hide()

        # Fill the combobox with the available bore
        self.c_bore_type.clear()
        for bore in BORE_NAME:
            self.c_bore_type.addItem(bore)
        # Avoid erase all the parameters when navigating though the bores
        self.previous_bore: dict[Any, Any] = dict()
        for bore_type in INIT_INDEX:
            self.previous_bore[bore_type] = None

        # If the bore is not set, initialize it with a 1_0
        if self.lam.bore is None:
            self.lam.bore = BoreFlower(
                Rarc=self.obj.get_Rbo() * 0.85,
                alpha=pi / (2 * self.obj.get_pole_pair_number()),
            )
        if self.lam.bore.alpha is None:
            self.lam.bore.alpha = 0
        self.lf_alpha.setValue(self.lam.bore.alpha)
        set_help(Bore, "alpha", self.in_alpha, self.lf_alpha)

        # Set the correct index for the type checkbox and display the object
        index = INIT_INDEX.index(type(self.lam.bore))
        self.c_bore_type.setCurrentIndex(index)

        # Update the bore widget
        self.s_update_bore()

        # Connect the bore
        self.c_bore_type.currentIndexChanged.connect(self.s_change_bore)
        self.lf_alpha.editingFinished.connect(self.set_alpha)
        self.c_alpha_unit.currentIndexChanged.connect(self.set_alpha)
        self.b_plot.clicked.connect(self.s_plot)
        self.b_cancel.clicked.connect(self.reject)
        self.b_ok.clicked.connect(self.valid_bore)

    def check(self):
        """Check that the current lamination have all the needed field set.

        Parameters
        ----------
        self: DBore
            A DBore object

        Returns
        -------
        error: str
            Error message (return None if no error)
        """
        return self.w_bore.problem()

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup."""
        self.saveNeeded.emit()

    def s_change_bore(self, index):
        """Signal to update the bore object and widget.

        Parameters
        ----------
        self : DBore
            A DBore object
        index : int
            Current index of the combobox
        """
        # Current bore is removed and replaced by the new one
        self.set_bore_type(index)
        self.s_update_bore()

    def s_plot(self):
        """Try to plot the lamination.

        Parameters
        ----------
        self : DBore
            A DBore object
        """
        # We have to make sure the bore is right before trying to plot it
        error = self.check()
        if self.lam.is_stator:
            name = "Stator"
        else:
            name = "Rotor"

        if error:  # Error => Display it
            err_msg = "Error in " + name + " bore definition:\n" + error
            getLogger(GUI_LOG_NAME).debug(err_msg)
            QMessageBox().critical(self, self.tr("Error"), err_msg)
        else:  # No error => Plot the lamination
            try:
                self.lam.plot()
                set_plot_gui_icon()
            except Exception as e:
                err_msg = (
                    "Error while plotting " + name + " in bore definition:\n" + str(e)
                )
                log_error(self, err_msg)

    def s_update_bore(self):
        """Update the bore widget.

        Parameters
        ----------
        self : DBore
            A DBore object
        """

        # Regenerate the pages with the new values
        self.w_bore.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_bore.deleteLater()
        self.w_bore = WIDGET_LIST[self.c_bore_type.currentIndex()](self.lam)
        self.w_bore.saveNeeded.connect(self.emit_save)
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_bore)
        self.main_layout.insertWidget(1, self.w_bore)

    def set_alpha(self):
        """Signal to update the value of alpha according to the line edit.

        Parameters
        ----------
        self : DBore
            A DBore object
        """
        alpha = self.lf_alpha.value() or 0
        if self.c_alpha_unit.currentIndex() == 1:  # deg
            alpha = alpha * pi / 180
        self.lam.bore.alpha = alpha
        self.w_bore.draft_changed()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def set_bore_type(self, index):
        """Initialize self.lam with the bore corresponding to index.

        Parameters
        ----------
        self : DBore
            A DBore object
        index : int
            Index of the selected bore type in the list
        """

        # Save the bore
        self.w_bore.apply_draft()
        type_before = type(self.lam.bore)
        self.previous_bore[type_before] = self.lam.bore

        # Call the corresponding constructor
        if self.previous_bore[INIT_INDEX[index]] is None:
            # No previous bore of this type
            page = WIDGET_LIST[index]  # No default value
            self.lam.bore = empty_object(page.bore_type, (*page.fields, "N"))
            self.lam.bore.alpha = self.previous_bore[type_before].alpha
        else:  # Load the previous bore of this type
            self.lam.bore = self.previous_bore[INIT_INDEX[index]]

        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def valid_bore(self):
        """Validate the bore and update the lamination.

        Parameters
        ----------
        self : DBore
            a DBore object
        """
        error = self.check()

        if error:  # Error => Display it
            QMessageBox().critical(self, self.tr("Error"), error)
        else:
            self.accept()
