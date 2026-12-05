"""Step to set several Holes."""

from typing import cast

from logging import getLogger

from numpy import pi
from PySide6.QtCore import Signal
from PySide6.QtWidgets import QMessageBox, QWidget

from pyleecan.gui.utils.set_plot_gui_icon import set_plot_gui_icon
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.ui_sm_hole_mag import Ui_SMHoleMag
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.w_hole_mag.w_hole_mag import WIDGET_LIST, WHoleMag
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    HolePage,
    empty_hole,
    first_magnet,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m50.p_hole_m50 import PHoleM50
from pyleecan._core.config.loggers import GUI_LOG_NAME
from pyleecan._core.errors import SlotCheckError


class SMHoleMag(Ui_SMHoleMag, QWidget):
    """Step to set several Holes."""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""
    # Information for DMachineSetup
    step_name = "Hole"
    """Name of the step in the navigation list"""

    def __init__(self, machine, material_dict, is_stator=False):
        """Initialize the widget according to machine.

        Parameters
        ----------
        self : SMHoleMag
            A SMHoleMag widget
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
        self.is_test = False  # True to hide the plots
        self.test_err_msg = None  # To test the error messages

        # Get the correct object to set
        if self.is_stator:
            self.obj = machine.stator
        else:
            self.obj = machine.rotor
        if self.obj.hole is None:
            self.obj.hole = list()

        # If the hole is not set, initialize it with a HoleM50
        if len(self.obj.hole) == 0:
            self.obj.hole.append(self.new_hole(machine.stator.winding.p * 2))
        self.set_hole_pitch(self.obj.hole[0].Zh)

        # Update all the hole tab
        # (the current hole types will be initialized)
        # print(type(self.obj.hole[0]).__name__)
        self.tab_hole.clear()
        for index in range(len(self.obj.hole)):
            self.add_tab(index)
        self.tab_hole.setCurrentIndex(0)

        # Set Help URL
        self.b_help.hide()

        # Connect the slot
        self.tab_hole.tabCloseRequested.connect(self.s_remove)
        self.b_add.clicked.connect(self.s_add)

        self.b_plot.clicked.connect(self.s_plot)

    def add_tab(self, index):
        """Add the tab of a hole."""
        tab = WHoleMag(
            self, is_mag=self.is_mag(), index=index, material_dict=self.material_dict
        )
        tab.saveNeeded.connect(self.emit_save)
        self.tab_hole.addTab(tab, "Hole Set " + str(index + 1))

    def apply_draft(self):
        """Put the holes being edited in the lamination, even if they are not finished."""
        for ii in range(self.tab_hole.count()):
            self.get_tab(ii).apply_draft()

    @staticmethod
    def check(lamination):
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

        # Check that everything is set
        for hole in lamination.hole:
            pages = [page for page in WIDGET_LIST if page.hole_type is type(hole)]
            if pages and issubclass(pages[0], HolePage):
                error = pages[0].check_hole(hole, lamination)
                if error is not None:
                    return error
                continue
            try:
                hole.check(lam=lamination)
            except SlotCheckError as error:
                return str(error)

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup."""
        self.saveNeeded.emit()

    def get_tab(self, index) -> WHoleMag:
        """Tab of a hole."""
        return cast(WHoleMag, self.tab_hole.widget(index))

    def is_mag(self):
        """False: no magnet in the holes (SyRM)."""
        return self.machine.type_machine != 5

    def new_hole(self, Zh):
        """Hole to fill, with the magnet of the first one."""
        magnet = None
        if self.is_mag():
            magnet = first_magnet(self.obj.hole[0] if self.obj.hole else None)
        return empty_hole(PHoleM50, Zh=Zh, magnet=magnet)

    def problem(self):
        """Message of what is wrong in the holes being edited (None if they are valid)."""
        problem = None
        count = self.tab_hole.count()
        for ii in range(count):  # All of them: to show their errors
            error = self.get_tab(ii).problem()
            if error is not None and problem is None:
                problem = f"Hole Set {ii + 1}: {error}" if count > 1 else error
        return problem

    def s_add(self):
        """Signal to add a new hole.

        Parameters
        ----------
        self : SMHoleMag
            a SMHoleMag object
        """
        self.obj.hole.append(self.new_hole(self.obj.hole[0].Zh))
        self.add_tab(len(self.obj.hole) - 1)

    def s_plot(self):
        """Try to plot the lamination.

        Parameters
        ----------
        self : SMHoleMag
            a SMHoleMag object
        """
        # Update p
        for hole in self.obj.hole:
            hole.Zh = self.machine.stator.winding.p * 2
        self.set_hole_pitch(self.obj.hole[0].Zh)

        # We have to make sure the hole is right before trying to plot it
        error = self.problem() or self.check(self.obj)
        if error:  # Error => Display it
            self.test_err_msg = "Error in Hole definition:\n" + error
            getLogger(GUI_LOG_NAME).debug(self.test_err_msg)
            QMessageBox().critical(self, self.tr("Error"), self.test_err_msg)
        else:  # No error => Plot the lamination
            try:
                self.obj.plot(is_show_fig=not self.is_test, machine=self.machine)
                set_plot_gui_icon()
            except Exception as e:
                self.test_err_msg = (
                    "Error while plotting Lamination in Hole definition:\n" + str(e)
                )
                getLogger(GUI_LOG_NAME).error(self.test_err_msg)
                QMessageBox().critical(self, self.tr("Error"), self.test_err_msg)

    def s_remove(self, index):
        """Signal to remove the last hole.

        Parameters
        ----------
        self : SMHoleMag
            a SMHoleMag object
        index : int
            Index of the tab to remove
        """
        if len(self.obj.hole) > 1:
            self.tab_hole.removeTab(index)
            self.obj.hole.pop(index)
            for ii in range(self.tab_hole.count()):
                self.tab_hole.setTabText(ii, "Hole Set " + str(ii + 1))

            self.emit_save()
        else:
            QMessageBox().warning(
                self,
                self.tr("Warning"),
                "Impossible to remove the hole as it is the last one defined",
            )
            return

    def set_hole_pitch(self, Zh):
        """Update out_hole_pitch with the correct value.

        Parameters
        ----------
        self : SMHoleMag
            A SMHoleMag object
        Zh : int
            The current value of Zh
        """
        Zh_txt = self.tr("Slot pitch: 360 / 2p = ")
        if Zh in [None, 0]:
            self.out_hole_pitch.setText(Zh_txt + "?")
        else:
            hole_pitch = 360.0 / Zh
            self.out_hole_pitch.setText(
                Zh_txt
                + "%.4g" % (hole_pitch)
                + " [°] = "
                + "%.4g" % (hole_pitch * pi / 180)
                + " [rad]"
            )
