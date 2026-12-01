from typing import cast

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QDialog, QMessageBox

from pyleecan._core.check import needed
from pyleecan.machine.lamination import Lamination
from pyleecan.slot.ventilation_circ import VentilationCirc
from pyleecan.gui.utils.set_plot_gui_icon import set_plot_gui_icon
from pyleecan.gui.utils.draft import empty_object
from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_circ.p_vent_circ import PVentCirc
from pyleecan.gui.dialog.d_machine_setup.dav_duct.ui_dav_duct import Ui_DAVDuct
from pyleecan.gui.dialog.d_machine_setup.dav_duct.w_vent.w_vent import WVent


class DAVDuct(Ui_DAVDuct, QDialog):
    """Dialog to setup the ventilations"""

    def __init__(self, lamination):
        """Initialize the widget according the current lamination

        Parameters
        ----------
        self : DAVDuct
            A DAVDuct widget
        lam : Lamination
            current lamination to edit
        """
        # Build the interface according to the .ui file
        QDialog.__init__(self)
        self.setWindowFlag(Qt.WindowType.WindowMinimizeButtonHint, True)
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.setupUi(self)

        self.obj = lamination  # Current object
        self.lam = lamination.model_copy(deep=True)  # Copy to modify

        # Init the GUI
        if len(self.lam.axial_vent) == 0:  # No vent => init circle
            self.lam.axial_vent.append(self.new_vent())

        self.tab_vent.clear()
        for idx_vent, vent in enumerate(self.lam.axial_vent):
            self.s_add(vent, idx_vent)
        self.tab_vent.setCurrentIndex(0)

        # Set Help URL
        self.b_help.hide()

        self.b_new.clicked.connect(self.s_add)
        self.tab_vent.tabCloseRequested.connect(self.s_remove)
        self.b_plot.clicked.connect(self.plot)
        self.b_cancel.clicked.connect(self.reject)
        self.b_ok.clicked.connect(self.valid_vent)

    def keyPressEvent(self, event):
        """Enter: the dialog is validated, and not closed by Qt"""
        if event.text() == "\r":
            self.valid_vent()
        event.accept()

    def get_tab(self, index) -> WVent:
        """Tab of a ventilation"""
        return cast(WVent, self.tab_vent.widget(index))

    def new_vent(self):
        """Ventilation to fill"""
        return empty_object(VentilationCirc, (*PVentCirc.fields, "Zh"))

    def s_add(self, vent=False, idx_vent=None):
        """Signal to add a new hole

        Parameters
        ----------
        self : DAVDuct
            A DAVDuct widget
        vent : Ventilation
            The ventilation to init the GUI with
        idx_vent : int
            Index of the ventilation in the lamination (None with a new one)
        """
        # Create a new hole if needed
        if type(vent) is bool:
            # Default Hole is Circular
            self.lam.axial_vent.append(self.new_vent())
            index = len(self.lam.axial_vent) - 1
        else:
            index = needed(idx_vent, "idx_vent")
        tab = WVent(self.lam, index=index)
        self.tab_vent.addTab(tab, "Set " + str(index + 1))

    def s_remove(self, index):
        """Signal to remove the last hole

        Parameters
        ----------
        self : DAVDuct
            a DAVDuct object
        index : int
            Index of the tab to remove
        """
        # The tabs are built again
        for ii in range(self.tab_vent.count()):
            self.get_tab(ii).apply_draft()
        if len(self.lam.axial_vent) > 1:
            self.tab_vent.removeTab(index)
            self.lam.axial_vent.pop(index)

        self.tab_vent.clear()
        for idx_vent, vent in enumerate(self.lam.axial_vent):
            self.s_add(vent, idx_vent)
        self.tab_vent.setCurrentIndex(0)

    def plot(self):
        """Plot the ventilation ducts according to the table

        Parameters
        ----------
        self : DAVDuct
            a DAVDuct object
        """
        # We have to make sure the hole is right before trying to plot it
        error = self.check()

        if error:  # Error => Display it
            QMessageBox().critical(self, self.tr("Error"), error)
        else:  # No error => Plot the hole (No winding for LamSquirrelCage)
            self.lam.plot()
            set_plot_gui_icon()

    def valid_vent(self):
        """Validate the new ventilation and update the lamination

        Parameters
        ----------
        self : DAVDuct
            a DAVDuct object
        """
        error = self.check()

        if error:  # Error => Display it
            QMessageBox().critical(self, self.tr("Error"), error)
        else:
            self.obj.axial_vent = self.lam.axial_vent
            self.accept()

    def check(self):
        """Check that all the ventilation are correctly set

        Parameters
        ----------
        self : DAVDuct
            a DAVDuct object

        Returns
        -------
        error : str or None
            Message of the error, None without error
        """
        for ii in range(self.tab_vent.count()):
            error = self.get_tab(ii).check()
            if error is not None:
                return "Vent " + str(ii + 1) + ": " + error
        return None
