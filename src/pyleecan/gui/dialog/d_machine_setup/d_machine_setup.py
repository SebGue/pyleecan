"""Main windows of the Machine Setup Tools."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from logging import getLogger
from os import listdir
from os.path import basename, dirname, isdir, join

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QFileDialog, QMessageBox, QWidget

from pyleecan.interfaces.motorcad.convert_mc import ConvertMC
from pyleecan.machine.machine import Machine
from pyleecan.definitions import DATA_DIR, config_dict
from pyleecan.gui.utils.log_error import log_error
from pyleecan._core.io.load import load, load_machine_materials
from pyleecan.gui.dialog.d_machine_setup import mach_index, mach_list
from pyleecan.gui.dialog.d_machine_setup.s_preview.s_preview import SPreview
from pyleecan.gui.dialog.d_machine_setup.s_simu.s_simu import SSimu
from pyleecan.gui.dialog.d_machine_setup.ui_d_machine_setup import Ui_DMachineSetup
from pyleecan._core.config.loggers import GUI_LOG_NAME
from pyleecan._core.config.user_files import is_library_file

# Flag for set the enable property of w_nav (List_Widget)
DISABLE_ITEM = Qt.ItemFlag.NoItemFlags
"""Flags of a step of the navigation list which cannot be selected yet"""
ENABLE_ITEM = Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled
"""Flags of a step of the navigation list which can be selected"""


class DMachineSetup(Ui_DMachineSetup, QWidget):
    """Main windows of the Machine Setup Tools."""

    if TYPE_CHECKING:
        # Page of the current step, for the type checkers
        w_step: Any
        """Page of the current step"""

    # Signal to update the simulation
    machineChanged = Signal()
    """Signal: the machine changed (to update the simulation)"""
    rejected = Signal()
    """Signal: the dialog is closed without saving"""

    def __init__(self, machine=None, material_dict=None, machine_path=""):
        """Initialize the GUI according to machine type.

        Parameters
        ----------
        self : DMachineSetup
            a DMachineSetup object
        machine : Machine
            Machine to edit
        material_dict: dict
            Materials dictionary (library + machine)
        machine_path : str
            Default loading path for machine
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setWindowFlag(Qt.WindowType.WindowMinimizeButtonHint, True)
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.setupUi(self)

        self.is_save_needed = False
        self.material_dict: Any = material_dict
        self.last_index = 0  # Index of the last step available
        self.step_index = 0  # Index of the current step

        # Saving arguments
        self.machine: Any = machine  # Possibly not finished
        if machine_path == "":
            self.machine_path = config_dict["MAIN"]["MACHINE_DIR"].replace("\\", "/")
        else:
            self.machine_path = machine_path.replace("\\", "/")
        self.load_dir = ""  # Last folder a machine was loaded from

        # Initialize the machine if needed
        if machine is None:
            self.machine = mach_list[0]["init_machine"].model_copy(deep=True)

        self.update_nav()
        self.set_nav(self.last_index)

        # Connect save/load button
        self.nav_step.currentRowChanged.connect(self.set_nav)
        self.b_save.clicked.connect(self.s_save)
        self.b_load.clicked.connect(self.s_load)

        self.qmessagebox_question = None

    def closeEvent(self, event):
        """Display a message before leaving.

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object
        event : QCloseEvent
            The closing event
        """

        if self.is_save_needed:
            quit_msg = self.tr(
                "Unsaved changes will be lost.\nDo you want to save the machine?"
            )
            reply = QMessageBox.question(
                self,
                self.tr("Please save before closing"),
                quit_msg,
                QMessageBox.StandardButton.Yes,
                QMessageBox.StandardButton.No,
            )
            self.qmessagebox_question = reply
            if reply == QMessageBox.StandardButton.Yes:
                self.s_save()

    def get_draft_step(self):
        """Current step, if it edits a draft of the current machine (else None)."""
        if (
            hasattr(self.w_step, "apply_draft")
            and getattr(self.w_step, "machine", None) is self.machine
        ):
            return self.w_step
        return None

    def get_load_dir(self):
        """Folder to load a machine from: the last one, else the one of the user,
        else the library of pyleecan.

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object

        Returns
        -------
        path : str
            Path of the folder
        """
        if self.load_dir:
            return self.load_dir
        if isdir(self.machine_path) and any(
            name.endswith((".json", ".mot")) for name in listdir(self.machine_path)
        ):
            return self.machine_path
        return join(DATA_DIR, "machine").replace("\\", "/")

    def get_machine_index(self):
        """Get the index corresponding to the current machine in the mach_list."""
        # Get the correct machine dictionary
        if type(self.machine) not in mach_index:
            QMessageBox().critical(
                self, self.tr("Error"), self.tr("Unknown machine type")
            )
            self.machine = mach_list[0]["init_machine"].model_copy(deep=True)
        return mach_index.index(type(self.machine))

    def reject(self):
        """Close the window (Escape)."""
        self.rejected.emit()
        self.close()

    def s_load(self):
        """Slot to load a machine from a .json file (triggered by b_load).

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object
        """
        ### TODO: handle material data, i.e. "connect", set new material, etc.

        # Ask the user to select a .json or .mot file to load
        load_path = str(
            QFileDialog.getOpenFileName(
                self,
                self.tr("Load file"),
                self.get_load_dir(),
                "Machine (*.json *.mot);; all (*.*)",
            )[0]
        )
        if load_path != "":
            try:
                # Update the machine path to remember the last used folder
                self.load_dir = dirname(load_path)
                if not is_library_file(load_path):
                    self.machine_path = self.load_dir

                # Load and convert file .mot in obj machine
                list_path = load_path.split(".")
                if list_path[-1] == "mot":
                    conv = ConvertMC()
                    machine = conv.convert_to_P(load_path)

                # Load and check type of instance
                else:
                    machine = load(load_path)
                if isinstance(machine, Machine):
                    self.machine = machine
                    load_machine_materials(self.material_dict, self.machine)
                else:
                    QMessageBox().critical(
                        self,
                        self.tr("Error"),
                        self.tr("The choosen file is not a machine file."),
                    )
                    return
                self.machineChanged.emit()
                self.is_save_needed = False
            except Exception as e:
                QMessageBox().critical(
                    self,
                    self.tr("Error"),
                    self.tr(
                        "The machine file is incorrect:\n",
                        "Please keep the \n, another " "message is following this one",
                    )
                    + type(e).__name__
                    + ": "
                    + str(e),
                )
                return
            self.update_nav()

    def s_next(self):
        """Signal to set the next step as accessible (and selected).

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object
        """
        next_index = self.nav_step.currentRow() + 1
        mach_dict = mach_list[self.get_machine_index()]

        draft_step = self.get_draft_step()
        problem = draft_step.problem() if draft_step is not None else None
        if problem is not None:
            error = problem
        elif next_index - 1 < len(mach_dict["start_step"]):
            error = self.w_step.check(self.machine)
        elif next_index - 1 < len(mach_dict["start_step"]) + len(
            mach_dict["stator_step"]
        ):
            error = self.w_step.check(self.machine.stator)
        else:
            error = self.w_step.check(self.machine.rotor)

        if error is not None:  # An error: display it in a popup
            QMessageBox().critical(self, self.tr("Error"), error)
        else:  # No error => Go to the next page
            self.nav_step.item(next_index).setFlags(ENABLE_ITEM)
            self.last_index = next_index
            self.nav_step.setCurrentRow(next_index)  # The row changed: set_nav is called

    def s_previous(self):
        """Signal to set the previous page of w_page_stack as accessible (and selected).

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object
        """
        next_index = self.nav_step.currentRow() - 1
        self.nav_step.setCurrentRow(next_index)

    def s_save(self):
        """Slot for saving the current machine to a json file.

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object

        Returns
        -------
        is_saved : bool
            False if the user cancels or if the save fails
        """
        # Ask the user to select a .m file to save
        if self.machine.name in ["", None]:
            save_file_path = QFileDialog.getSaveFileName(
                self, self.tr("Save file"), self.machine_path, "Json (*.json)"
            )[0]
        else:
            def_path = join(self.machine_path, self.machine.name + ".json")
            save_file_path = QFileDialog.getSaveFileName(
                self, self.tr("Save file"), def_path, "Json (*.json)"
            )[0]
        save_file_path = save_file_path.replace("\\", "/")

        if is_library_file(save_file_path):
            log_error(
                self,
                "The library of pyleecan can't be modified (its files are replaced by"
                " each version): please select another folder",
            )
            return False
        # Avoid bug due to user closing the popup witout selecting a file
        if save_file_path != "":
            # An unfinished machine can be saved, with its empty fields
            if self.get_draft_step() is not None:
                self.w_step.apply_draft()
            # Set the machine name to match the file name
            self.machine.name = str(basename(str(save_file_path)))[:-5]
            # Save the machine file
            getLogger(GUI_LOG_NAME).info(
                "Saving " + self.machine.name + " in folder " + dirname(save_file_path)
            )
            try:
                self.machine.save(save_file_path)
            except Exception as e:
                err_msg = (
                    "Error while saving machine " + self.machine.name + ":\n" + str(e)
                )
                log_error(self, err_msg)
                return False
            # To update the machine name field (if first page)
            self.set_nav(self.nav_step.currentRow())
            # Update the machine path to remember the last used folder
            self.machine_path = dirname(save_file_path)
            # Notify the project GUI that the machine has changed
            self.machineChanged.emit()
            self.is_save_needed = False
            return True
        return False

    def s_save_close(self):
        """Signal to save and close.

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object
        """
        to_close = self.s_save()
        if to_close:
            self.close()

    def save_needed(self):
        """Set is_save_needed to True."""
        self.is_save_needed = True

    def set_nav(self, index):
        """Select the current widget according to the current machine type
        and the current nav index.

        Parameters
        ----------
        self : DMachineSetup
            A DMachineSetup object
        index : int
            Current index of nav_step
        """
        # The draft of the current step goes in the machine (not the one of a machine
        # replaced by s_load)
        step = self.get_draft_step()
        if step is not None:
            problem = step.problem()
            if problem is not None and index > self.step_index:
                # The later steps need this one
                self.nav_step.blockSignals(True)
                self.nav_step.setCurrentRow(self.step_index)
                self.nav_step.blockSignals(False)
                QMessageBox().critical(self, self.tr("Error"), problem)
                return
            step.apply_draft()
            if problem is not None:
                self.update_enable_nav()
        self.step_index = index

        # Get the step list of the current machine
        mach_dict = mach_list[self.get_machine_index()]
        step_list = list()
        step_list.extend(mach_dict["start_step"])
        step_list.extend(mach_dict["stator_step"])
        step_list.extend(mach_dict["rotor_step"])
        step_list.append(SPreview)
        step_list.append(SSimu)
        is_stator = "Stator" in self.nav_step.currentItem().text()

        # Regenerate the step with the current values.
        # set_nav can run inside a signal emitted by a child of the current
        # step (e.g. the machine type combobox in SMachineType). Deleting the
        # step right away (setParent(None) + dropping the last Python
        # reference) frees that child while Qt is still inside its method,
        # which segfaults with PySide6 (issue #750). Detach it now and let Qt
        # delete it once control is back in the event loop.
        old_step = self.w_step
        self.main_layout.removeWidget(old_step)
        old_step.hide()
        old_step.deleteLater()
        self.w_step = step_list[index](
            machine=self.machine, material_dict=self.material_dict, is_stator=is_stator
        )
        self.w_step.b_previous.clicked.connect(self.s_previous)
        if index != len(step_list) - 1:
            self.w_step.b_next.setText(self.tr("Next"))
            self.w_step.b_next.clicked.connect(self.s_next)
        # else:
        #     self.w_step.b_next.setText(self.tr("Save and Close"))
        #     self.w_step.b_next.clicked.connect(self.s_save_close)

        self.w_step.saveNeeded.connect(self.save_needed)
        # Refresh the GUI
        self.main_layout.insertWidget(1, self.w_step)

    def update_enable_nav(self):
        """Enable the steps which can be reached, according to the machine."""
        # Load for readibility
        nav = self.nav_step
        machine = self.machine
        mach_dict = mach_list[self.get_machine_index()]
        # First we disable all the item in the navigation widget
        for ii in range(0, nav.count()):
            nav.item(ii).setFlags(DISABLE_ITEM)
        # First step is always available
        nav.item(0).setFlags(ENABLE_ITEM)
        index = 1
        # Check the start steps
        for step in mach_dict["start_step"]:
            if step.check(machine) is not None:
                self.last_index = index - 1
                return None  # Exit at the first fail
            nav.item(index).setFlags(ENABLE_ITEM)
            index += 1
        # Check the stator steps
        for step in mach_dict["stator_step"]:
            if step.check(machine.stator) is not None:
                self.last_index = index - 1
                return None  # Exit at the first fail
            nav.item(index).setFlags(ENABLE_ITEM)
            index += 1
        # Check the rotor steps
        for step in mach_dict["rotor_step"]:
            if step.check(machine.rotor) is not None:
                self.last_index = index - 1
                return None  # Exit at the first fail
            nav.item(index).setFlags(ENABLE_ITEM)
            index += 1
        # Enable and select FEMM Simulation
        nav.item(index).setFlags(ENABLE_ITEM)
        self.last_index = index

    def update_nav(self, next_step=None):
        """Update the nav list to match the step of the current machine."""
        mach_dict = mach_list[self.get_machine_index()]
        self.nav_step.blockSignals(True)
        self.nav_step.clear()
        index = 1
        for step in mach_dict["start_step"]:
            self.nav_step.addItem(" " + str(index) + ": " + step.step_name)
            index += 1
        for step in mach_dict["stator_step"]:
            self.nav_step.addItem(" " + str(index) + ": Stator " + step.step_name)
            index += 1
        for step in mach_dict["rotor_step"]:
            if index < 10:
                self.nav_step.addItem(" " + str(index) + ": Rotor " + step.step_name)
            else:
                self.nav_step.addItem(str(index) + ": Rotor " + step.step_name)
            index += 1
        # Adding step Machine Summary
        if index < 10:
            self.nav_step.addItem(" " + str(index) + ": " + SPreview.step_name)
        else:
            self.nav_step.addItem(str(index) + ": " + SPreview.step_name)
        index += 1
        # Adding Simulation Step
        if index < 10:
            self.nav_step.addItem(" " + str(index) + ": " + SSimu.step_name)
        else:
            self.nav_step.addItem(str(index) + ": " + SSimu.step_name)
        # Update GUI and select correct step
        self.update_enable_nav()
        self.nav_step.blockSignals(False)
        if next_step is None:
            self.nav_step.setCurrentRow(self.last_index)
        else:
            self.nav_step.setCurrentRow(next_step)


        # As the current row have change, set_nav is called
