from typing import Any, cast

from numpy import pi
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QDialog, QMessageBox, QWidget

from pyleecan._core.check import needed
from pyleecan.slot.hole_ud import HoleUD
from pyleecan.gui.utils.log_error import log_error
from pyleecan._core.io.load import load
from pyleecan.gui import gui_option
from pyleecan.gui.utils.spin_info import set_spin_info
from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_ud.ui_p_vent_ud import Ui_PVentUD
from pyleecan.gui.dxf.dxf_surf import DXF_Surf
from pyleecan._core.errors import SlotCheckError


class PVentUD(Ui_PVentUD, QWidget):
    """Page to set the slot from DXF"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""
    # Information for WslotMag
    hole_name = "Import from DXF"
    """Name of the hole in the combobox"""
    hole_type = HoleUD
    """Hole class of the page"""

    def __init__(self, lam=None, vent=None):
        """Initialize the widget according the current lamination

        Parameters
        ----------
        self : PVentUD
            A PVentUD widget
        lam : Lamination
            current lamination to edit
        vent : VentUD
            current ventilation to edit
        """
        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)

        # Set properties
        self.lam: Any = lam  # Possibly not finished
        self.vent: Any = vent
        self.u = gui_option.unit

        # Set vent values
        set_spin_info(self.si_Zh, HoleUD, "Zh", self.in_Zh)
        if self.vent.Zh is None:
            self.vent.Zh = 8
        self.si_Zh.setValue(self.vent.Zh)

        # Setup Path selector for Json files
        self.w_path_json.obj = None
        self.w_path_json.param_name = ""
        self.w_path_json.verbose_name = "Load from json"
        self.w_path_json.extension = "JSON file (*.json)"
        self.w_path_json.update_widget()

        # Update the GUI according to the current slot
        self.update_graph()
        self.w_out.comp_output()

        # Connect the signals
        self.b_dxf.clicked.connect(self.open_DXF_Surf)
        self.w_path_json.pathChanged.connect(self.load_hole)
        self.si_Zh.valueChanged.connect(self.set_Zh)

    def set_Zh(self):
        """Signal to update the value of Zh according to the line edit

        Parameters
        ----------
        self : PVentUD
            A PVentUD object
        """
        self.vent.Zh = self.si_Zh.value()
        self.update_graph()
        self.w_out.comp_output()

    def check(self):
        """Check that the current machine have all the needed field set

        Parameters
        ----------
        self : PVentUD
            A PVentUD object

        Returns
        -------
        error: str
            Error message (return None if no error)
        """

        # Check that everything is set
        if self.vent.Zh is None:
            return self.tr("You must set Zh !")
        elif self.vent.Alpha0 is None:
            self.vent.Alpha0 = 0
        return None

    def update_graph(self):
        """Plot the lamination with/without the slot"""
        # Use a copy to avoid changing the main object
        lam = self.lam.model_copy(deep=True)
        try:
            self.vent.check(lam=self.lam)
            lam.axial_vent = [self.vent]
        except SlotCheckError:
            # Plot only the lamination
            lam.axial_vent = list()
        # Plot the lamination in the viewer fig
        lam.plot(fig=self.w_viewer.fig, is_show_fig=False)

        # Update the Graph
        self.w_viewer.axes.set_axis_off()
        self.w_viewer.axes.axis("equal")
        if self.w_viewer.axes.get_legend() is not None:
            self.w_viewer.axes.get_legend().remove()
        self.w_viewer.draw()

    def load_hole(self):
        """Load the selected json file and display the hole"""
        # Check that the json file is correct
        try:
            vent = load(self.w_path_json.get_path())
        except Exception as e:
            log_error(
                self,
                "Error when loading json file for user-defined cooling duct:\n"
                + str(e),
            )
            return
        # Check that the json file contain a HoleUD
        if not isinstance(vent, HoleUD):
            log_error(
                self,
                "Error when loading json file for user-defined cooling duct:\nThe file doesn't contain a HoleUD ("
                + str(type(vent))
                + ")",
            )
            return

        # Update the slot object
        for name in type(vent).model_fields:  # keep pointer
            setattr(self.vent, name, getattr(vent, name))
        # Update GUI widget according to hole
        self.si_Zh.blockSignals(True)
        self.si_Zh.setValue(self.vent.Zh)
        self.si_Zh.blockSignals(False)
        self.vent.Alpha0 = cast(Any, self.parent()).lf_Alpha0.value()

        # Update the new GUI according to the new vent
        self.update_graph()
        self.w_out.comp_output()

    def open_DXF_Surf(self):
        """Open the GUI to define the HoleUD"""
        try:
            # Init GUI with lamination parameters
            self.dxf_gui = DXF_Surf(Zh=self.vent.Zh, lam=self.lam)
            self.dxf_gui.setWindowFlags(Qt.WindowType.Window)  # To maximize the GUI
            self.dxf_gui.show()
            # Update the vent when saving
            self.dxf_gui.accepted.connect(self.set_dxf_path)
        except Exception as e:
            log_error(
                self, "Error when opening DXF import GUI for cooling duct:\n" + str(e)
            )

    def set_dxf_path(self):
        """Update the vent according to the file defined by DXF_Slot"""
        # Get the saving path from DXF_Slot
        self.w_path_json.set_path_txt(needed(self.dxf_gui, "dxf_gui").save_path)
        # Update vent and GUI
        self.load_hole()
        self.dxf_gui = None

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup"""
        self.saveNeeded.emit()
