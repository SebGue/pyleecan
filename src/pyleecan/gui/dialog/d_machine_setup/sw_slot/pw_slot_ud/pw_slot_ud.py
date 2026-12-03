from typing import Any

from numpy import pi
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QDialog, QMessageBox, QWidget

from pyleecan._core.check import needed
from pyleecan.machine.lamination import Lamination
from pyleecan.slot.slot_ud import SlotUD
from pyleecan.slot.slot_ud2 import SlotUD2
from pyleecan.gui.utils.log_error import log_error
from pyleecan._core.io.load import load
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot_ud.ui_pw_slot_ud import Ui_PWSlotUD
from pyleecan.gui.dxf.dxf_slot import DXF_Slot
from pyleecan._core.errors import SlotCheckError


class PWSlotUD(Ui_PWSlotUD, QWidget):
    """Page to set the slot from DXF"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""
    ZsChanged = Signal()
    """Signal: the number of slots changed (slot loaded)"""

    # Information for WslotMag
    slot_name = "Import from DXF"
    """Name of the slot in the combobox"""
    notch_name = "Import from DXF"
    """Name for the combobox of the notches (None: not a notch)"""
    slot_type = SlotUD
    """Slot class of the page"""

    def __init__(self, lamination=None, material_dict=None, notch_obj=None):
        """Initialize the widget according to lamination

        Parameters
        ----------
        self : PWSlotUD
            A PWSlotUD widget
        lamination : Lamination
            current lamination to edit
        material_dict: dict
            Materials dictionary (library + machine)
        notch_obj : notch
            current notch to edit
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)

        # Set properties
        self.lamination: Any = lamination  # Possibly not finished
        self.slot: Any = self.lamination.slot
        self.u = gui_option.unit
        self.material_dict = material_dict
        self.dxf_gui = None  # Link to the popup
        self.is_notch = notch_obj is not None
        self.notch_obj = notch_obj
        self.test_err_msg = None  # To store error message for tests

        # Setup Path selector for Json files
        self.w_path_json.obj = None
        self.w_path_json.param_name = ""
        self.w_path_json.verbose_name = "Load from json"
        self.w_path_json.extension = "JSON file (*.json)"
        self.w_path_json.update_widget()

        # Wedge setup
        if self.is_notch:
            self.g_wedge.hide()
            self.b_dxf.setText("Define Notch from DXF")
        else:
            self.g_wedge.setChecked(self.slot.wedge_mat is not None)
            self.w_wedge_mat.setText("Wedge Material")
            if self.lamination.mat_type is not None and self.lamination.mat_type.name not in [
                "",
                None,
            ]:
                self.w_wedge_mat.def_mat = self.lamination.mat_type.name
            else:
                self.w_wedge_mat.def_mat = "M400-50A"
            self.set_wedge()

        # Update the GUI according to the current slot
        self.update_graph()
        self.w_out.comp_output()

        # Connect the signals
        self.b_dxf.clicked.connect(self.open_DXF_Slot)
        self.w_path_json.pathChanged.connect(self.load_slot)
        self.g_wedge.toggled.connect(self.set_wedge)

    @staticmethod
    def check(lam):
        """Check that the current machine have all the needed field set

        Parameters
        ----------
        lam: LamSlotWind
            Lamination to check

        Returns
        -------
        error: str
            Error message (return None if no error)
        """

        # Constraints
        try:
            lam.slot.check(lam=lam)
        except SlotCheckError as error:
            return str(error)

        # Output
        try:
            yoke_height = lam.comp_height_yoke()
        except Exception as error:
            return "Unable to compute yoke height:" + str(error)

        if yoke_height <= 0:
            return "The slot height is greater than the lamination !"

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup"""
        self.saveNeeded.emit()

    def load_slot(self):
        """Load the selected json file and display the slot"""
        # Check that the json file is correct
        try:
            slot = load(self.w_path_json.get_path())
        except Exception as e:
            QMessageBox().critical(
                self,
                self.tr("Error"),
                self.tr("Error when loading file:\n" + str(e)),
            )
            return
        # Check that the json file contain a SlotUD
        if not isinstance(slot, (SlotUD, SlotUD2)):
            QMessageBox().critical(
                self,
                self.tr("Error"),
                self.tr(
                    "The choosen file is not a SlotUD file (" + str(type(slot)) + ")"
                ),
            )
            return

        # Update the slot object
        self.lamination.slot = slot
        self.slot = self.lamination.slot
        self.ZsChanged.emit()
        self.set_wedge()

        try:
            # Update the new GUI according to the slot
            self.update_graph()
            self.w_out.comp_output()
        except:
            QMessageBox().critical(
                self,
                self.tr("Error"),
                self.tr("An error occured while updating the plot."),
            )

    def open_DXF_Slot(self):
        """Open the GUI to define the SlotUD"""
        # Init GUI with lamination parameters
        self.dxf_gui = DXF_Slot(
            Zs=self.slot.Zs, lam=self.lamination, is_notch=self.is_notch
        )
        self.dxf_gui.setWindowFlags(Qt.WindowType.Window)  # To maximize the GUI
        self.dxf_gui.show()
        # Update the slot when saving
        self.dxf_gui.accepted.connect(self.set_dxf_path)

    def set_dxf_path(self):
        """Update the slot according to the file defined by DXF_Slot"""
        # Get the saving path from DXF_Slot
        self.w_path_json.set_path_txt(needed(self.dxf_gui, "dxf_gui").save_path)
        # Update slot and GUI
        self.load_slot()
        self.dxf_gui = None

    def set_wedge(self):
        """Setup the slot wedge according to the GUI"""
        if self.g_wedge.isChecked():
            if isinstance(self.slot, SlotUD2) and self.slot.wedge_surf_list in [
                None,
                list(),
            ]:
                self.test_err_msg = "To add wedges on imported slot, please select wedges surface during the import"
                log_error(self, self.test_err_msg)
                self.g_wedge.setChecked(False)
                return
            self.w_wedge_mat.update_widget(self.slot, "wedge_mat", self.material_dict)
        else:
            self.slot.wedge_mat = None
        self.update_graph()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def update_graph(self):
        """Plot the lamination with/without the slot"""
        # Use a copy to avoid changing the main object
        lam = self.lamination.model_copy(deep=True)
        try:
            self.slot.check(lam=self.lamination)
            lam.slot = self.slot
        except Exception:
            # Plot only the lamination
            lam = Lamination.from_object(lam)
        # Plot the lamination in the viewer fig
        lam.plot(fig=self.w_viewer.fig, is_show_fig=False)

        # Update the Graph
        self.w_viewer.axes.set_title("")
        self.w_viewer.axes.set_axis_off()
        self.w_viewer.axes.axis("equal")
        if self.w_viewer.axes.get_legend() is not None:
            self.w_viewer.axes.get_legend().remove()
        self.w_viewer.draw()
