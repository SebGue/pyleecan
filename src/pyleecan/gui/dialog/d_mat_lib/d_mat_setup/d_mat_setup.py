"""Dialog to show and edit a material."""

from typing import Any, cast
from pyleecan._core.logger_context import get_logger
from logging import getLogger
from os.path import dirname, isfile, join

import matplotlib.pyplot as plt
from numpy import array, array_equal, transpose
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QDialog, QMessageBox

from pyleecan.gui.utils.log_error import log_error

from pyleecan.import_data.import_matrix import ImportMatrix
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.import_data.import_matrix_xls import ImportMatrixXls
from pyleecan.material.material import Material
from pyleecan.gui.utils.set_plot_gui_icon import set_plot_gui_icon
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_mat_lib.d_mat_setup.ui_d_mat_setup import Ui_DMatSetup
from pyleecan.gui.utils.draft import DirectDraft
from pyleecan.gui.utils.float_field import FloatField
from pyleecan.gui.utils.spin_info import set_help
from pyleecan._core.config.loggers import GUI_LOG_NAME


FIELDS = (
    # widget, part of the material, field, unit of the widget, fields with the same value
    ("rho_elec", "elec", "rho", None, ()),
    ("alpha_elec", "elec", "alpha", None, ()),
    ("mur_lin", "mag", "mur_lin", None, ()),
    ("Brm20", "mag", "Brm20", None, ()),
    ("alpha_Br", "mag", "alpha_Br", "%", ()),
    ("Wlam", "mag", "Wlam", "m", ()),
    ("cost_unit", "eco", "cost_unit", None, ()),
    ("Cp", "HT", "Cp", None, ()),
    ("alpha", "HT", "alpha", None, ()),
    ("L", "HT", "lambda_x", None, ("lambda_y", "lambda_z")),
    ("Lx", "HT", "lambda_x", None, ()),
    ("Ly", "HT", "lambda_y", None, ()),
    ("Lz", "HT", "lambda_z", None, ()),
    ("rho_meca", "struct", "rho", None, ()),
    ("E", "struct", "Ex", "GPa", ("Ey", "Ez")),
    ("Ex", "struct", "Ex", "GPa", ()),
    ("Ey", "struct", "Ey", "GPa", ()),
    ("Ez", "struct", "Ez", "GPa", ()),
    ("G", "struct", "Gxy", "GPa", ("Gxz", "Gyz")),
    ("Gxy", "struct", "Gxy", "GPa", ()),
    ("Gxz", "struct", "Gxz", "GPa", ()),
    ("Gyz", "struct", "Gyz", "GPa", ()),
    ("nu", "struct", "nu_xy", None, ("nu_xz", "nu_yz")),
    ("nu_xy", "struct", "nu_xy", None, ()),
    ("nu_xz", "struct", "nu_xz", None, ()),
    ("nu_yz", "struct", "nu_yz", None, ()),
)
"""Fields edited by the material dialog: (widget, part of the material, field, unit of the widget, fields with the same value)"""


class DMatSetup(Ui_DMatSetup, QDialog):
    """Dialog to show and edit a material."""

    # Signal to DMatLib to update material treeview
    saveNeededChanged = Signal()
    """Signal to DMatLib: the material is modified, saved or canceled (* of the name)"""
    materialToDelete = Signal()
    """Signal to DMatLib: the material is to delete"""
    materialToRename = Signal()
    """Signal to DMatLib: the name or path of the material changed"""
    materialToRevert = Signal()
    """Signal to DMatLib: the material goes back to its reference"""
    materialToSave = Signal()
    """Signal to DMatLib: the material is to save (reference, file, machine)"""

    def __init__(self, parent=None, material=None):
        """Dialog for edit/show material properties.

        Parameters
        ----------
        material : Material
            material to edit
        parent : Widget
            Parent Widget (DMatLib)
        material : Material
            Material object to show/edit
        """
        # Build the interface according to the .ui file
        QDialog.__init__(self)
        self.setWindowFlag(Qt.WindowType.WindowMinimizeButtonHint, True)
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.setupUi(self)

        self.is_save_needed = False
        self.init_name = None  # Initial name of current Material (to revert rename)
        self.init_path = None  # Initial part of current Material (for rename)
        # Current material being edited (set_material), with all its parts
        self.mat: Any = None

        # Unit setup
        self.unit_Wlam.setText("[" + gui_option.unit.get_m_name() + "]")

        set_help(Material, "name", self.in_name, self.le_name)
        set_help(
            Material, "is_isotropic", self.cb_material_type, self.in_material_type
        )
        self.float_fields = {}

        # Set initial material
        if material is not None:
            self.set_material(material=material)

        # === setup signals ===
        # General
        self.le_name.editingFinished.connect(self.set_name)
        for widget, *_ in FIELDS:
            edit = getattr(self, "lf_" + widget)
            edit.editingFinished.connect(self.read_fields)
        self.cb_material_type.currentIndexChanged.connect(self.set_is_isotropic)
        # Elec
        # Magnetics
        self.b_plot_BrmHc.clicked.connect(self.plot_BrmHc)
        self.b_plot_BrmHc.setToolTip(
            "Plot Magnetic remanent flux density and Magnetic \nexcitation coercitivity as a function of temperature"
        )
        # Economical
        # Thermics
        # Mechanics
        self.tab_values.saveNeeded.connect(self.set_table_values)
        self.c_type_material.currentIndexChanged.connect(self.change_type_material)

        # Losses
        self.tab_values_losses.saveNeeded.connect(self.set_table_values_losses)
        self.b_plot_losses.clicked.connect(self.s_plot_losses)

        self.ax = None
        self.fig = None

        # Connect buttons
        self.b_delete.clicked.connect(lambda: self.materialToDelete.emit())
        self.b_save.clicked.connect(self.save)
        self.b_cancel.clicked.connect(lambda: self.materialToRevert.emit())

    def change_type_material(self):
        """Hide or show units that need to be defined depending on the type of the material.

        Parameters
        ----------
        self :
            A DMatSetup object

        Returns
        -------
        None
        """

        if self.c_type_material.currentIndex() == 0:  # Linear
            self.b_plot_BrmHc.setHidden(True)
            self.in_Brm20.setHidden(True)
            self.lf_Brm20.setHidden(True)
            self.unit_Brm20.setHidden(True)
            self.in_alpha_Br.setHidden(True)
            self.lf_alpha_Br.setHidden(True)
            self.unit_alpha_Br.setHidden(True)
            self.nav_mag.setCurrentIndex(0)

        elif self.c_type_material.currentIndex() == 1:  # Magnetic
            self.b_plot_BrmHc.setHidden(False)
            self.in_Brm20.setHidden(False)
            self.lf_Brm20.setHidden(False)
            self.unit_Brm20.setHidden(False)
            self.in_alpha_Br.setHidden(False)
            self.lf_alpha_Br.setHidden(False)
            self.unit_alpha_Br.setHidden(False)
            self.nav_mag.setCurrentIndex(0)

        else:  # Lamination
            self.nav_mag.setCurrentIndex(1)

    def plot_BrmHc(self):
        """Plot the magnet material property as fct of temperature.

        Parameters
        ----------
        self :
            A DMatSetup object
        """
        try:
            self.mat.mag.plot_BrmHc()
        except Exception as e:
            log_error(self, "Error while for Brm/Hc plot:\n" + str(e))

    def problem(self):
        """Message of the refused values (None if there is none)."""
        self.read_fields()  # Text being typed
        errors = [field.draft.error_message for field in self.float_fields.values()]
        return "\n".join(error for error in errors if error is not None) or None

    def read_fields(self):
        """Put the values typed by the user in the material."""
        changes = [field.read() for field in self.float_fields.values()]
        if any(changes):
            self.set_save_needed(is_save_needed=True)

    def s_plot_losses(self):
        """Signal to plot the value of the Loss table.

        Parameters
        ----------
        self :
            A DMatSetup object

        Returns
        -------
        None
        """
        try:
            data = self.tab_values_losses.data
        except Exception as e:
            self.test_err_msg = f"Error while plotting losses, {e}"
            log_error(
                self,
                self.test_err_msg,
                get_logger(self.mat.mag),
                is_popup=True,
                is_warning=False,
            )

        if len(data.shape) == 2 and data.shape[1] == 3:
            # Data in column
            self.fig, self.ax = plt.subplots()
            a = data[0, 0]
            temp = 0
            end = 0
            one_curve = True
            while temp < data.shape[0] - 1:
                temp += 1
                if a != data[temp, 0]:
                    a = format(a, ".8g")
                    one_curve = False
                    self.ax.plot(
                        data[end:temp, 1],
                        data[end:temp, 2],
                        label=f" {a} [Hz]",
                    )
                    end = temp
                    a = data[temp, 0]

            if one_curve:
                a = format(data[0, 0], ".8g")
                self.ax.plot(
                    data[:, 1],
                    data[:, 2],
                    label=f" {a} [Hz]",
                )

            else:
                a = format(a, ".8g")
                self.ax.plot(
                    data[end:temp, 1],
                    data[end:temp, 2],
                    label=f" {a} [Hz]",
                )

            self.ax.set_xlabel("B [T]")
            self.ax.set_ylabel("Loss [W/Kg]")
            self.ax.set_xlim(left=min(data[:, 1]))
            self.ax.set_ylim(bottom=min(data[:, 2]))

            self.ax.legend()
            self.ax.set_yscale("log")
            self.ax.grid(True)
            self.ax.set_title("Curve Loss(B)")

            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(f"{self.mat.name}: Curve Loss(B)")

            self.fig.show()

        set_plot_gui_icon()

    def save(self):
        """Ask to save the material, if its values are valid."""
        problem = self.problem()
        if problem is not None:
            QMessageBox().critical(self, self.tr("Error"), problem)
            return
        self.materialToSave.emit()

    def set_default(self, attr):
        """When mat.elec or mat.mag are None, initialize with default values.

        Parameters
        ----------
        self : DMatSetup
            A DMatSetup widget
        attr : str
            name of the property to set
        """
        setattr(self.mat, attr, type(getattr(Material(), attr))())

    def set_fields(self):
        """Link the widgets to the fields of the material."""
        for widget, part, name, unit, links in FIELDS:
            draft = DirectDraft(getattr(self.mat, part), links=links)
            self.float_fields[widget] = FloatField(
                draft,
                name,
                getattr(self, "lf_" + widget),
                label=getattr(self, "in_" + widget, None),
                unit=unit,
            )

    def set_is_isotropic(self):
        """Signal to update the value of is_isotropic according to the checkbox.

        Parameters
        ----------
        self :
            A DMatSetup object

        Returns
        -------
        None
        """
        if self.cb_material_type.currentText() == "Isotropic":
            self.mat.is_isotropic = True
            self.nav_meca.setCurrentIndex(1)
            self.nav_ther.setCurrentIndex(1)
        elif self.cb_material_type.currentText() == "Orthotropic":
            self.mat.is_isotropic = False
            self.nav_meca.setCurrentIndex(0)
            self.nav_ther.setCurrentIndex(0)

        self.set_save_needed(is_save_needed=True)

    def set_material(self, material, is_save_needed=False):
        """Update the current material and setup all the widgets.

        Parameters
        ----------
        self : DMatSetup
            A DMatSetup object
        material : Material
            The material to edit/show
        is_save_needed : bool
            True if the material is different from the reference
        """
        old_mat = self.mat
        self.mat = material
        self.init_name = self.mat.name  # Keep to revert rename
        self.init_path = self.mat.path
        getLogger(GUI_LOG_NAME).debug(
            "DMatSetup: Setting material " + str(self.mat.name)
        )

        self.le_name.setText(self.mat.name)
        self.cb_material_type.blockSignals(True)
        if self.mat.is_isotropic:
            self.cb_material_type.setCurrentIndex(1)
            self.nav_meca.setCurrentIndex(1)
            self.nav_ther.setCurrentIndex(1)
        else:
            self.cb_material_type.setCurrentIndex(0)
            self.nav_meca.setCurrentIndex(0)
            self.nav_ther.setCurrentIndex(0)
        self.cb_material_type.blockSignals(False)
        # === check material attribute and set values ===
        # Elec
        if self.mat.elec is None:
            self.set_default("elec")

        # Economical
        if self.mat.eco is None:
            self.set_default("eco")

        # Thermics
        if self.mat.HT is None:
            self.set_default("HT")
        # Structural
        if self.mat.struct is None:
            self.set_default("struct")
        # Magnetical
        if self.mat.mag is None:
            self.set_default("mag")

        self.set_fields()
        # Setup tab values
        if not isinstance(self.mat.mag.BH_curve, ImportMatrixVal):
            self.g_BH_import.setChecked(False)
        elif array_equal(self.mat.mag.BH_curve.value, array([[0, 0]])):
            self.g_BH_import.setChecked(False)
        else:
            self.g_BH_import.setChecked(True)
        self.tab_values.setWindowFlags(self.tab_values.windowFlags() & ~Qt.WindowType.Dialog)
        self.tab_values.title = self.g_BH_import.title()
        self.tab_values.N_row_txt = "Nb of Points"
        self.tab_values.shape_min = (None, 2)
        self.tab_values.col_header = ["H [A/m]", "B [T]"]
        self.tab_values.unit_order = ["First column H", "First column B"]
        self.tab_values.button_plot_title = "B(H)"
        self.tab_values.si_col.hide()
        self.tab_values.in_col.hide()
        self.tab_values.b_close.hide()
        self.tab_values.b_import.setHidden(False)
        self.tab_values.b_export.setHidden(False)

        if isinstance(self.mat.mag.BH_curve, ImportMatrixXls):
            try:
                self.mat.mag.BH_curve = ImportMatrixVal(
                    value=self.mat.mag.BH_curve.get_data()
                )
            except Exception as e:
                logger = getLogger(GUI_LOG_NAME)
                logger.error(
                    "Unable to import B(H) curve from Excel for "
                    + str(self.mat.name)
                    + ":\n"
                    + str(e),
                )
                self.mat.mag.BH_curve = ImportMatrixVal(value=array([[0, 0]]))
            self.tab_values.data = self.mat.mag.BH_curve.get_data()
        elif not isinstance(self.mat.mag.BH_curve, ImportMatrixVal):
            self.mat.mag.BH_curve = ImportMatrixVal(value=array([[0, 0]]))
            self.tab_values.data = array([[0, 0]])
        elif self.mat.mag.BH_curve.get_data() is not None:
            self.tab_values.data = self.mat.mag.BH_curve.get_data()
        else:
            self.mat.mag.BH_curve = ImportMatrixVal(value=array([[0, 0]]))
            self.tab_values.data = array([[0, 0]])
        self.tab_values.update_widget()

        if isinstance(self.mat.mag.BH_curve, ImportMatrixVal) and not array_equal(
            cast(Any, self.mat.mag.BH_curve.value), array([[0, 0]])
        ):
            self.c_type_material.setCurrentIndex(2)
        elif self.mat.mag.Brm20 is None and self.mat.mag.alpha_Br is None:
            self.c_type_material.setCurrentIndex(0)
        elif self.mat.mag.Brm20 != 0 or self.mat.mag.alpha_Br != 0:
            self.c_type_material.setCurrentIndex(1)
        else:
            self.c_type_material.setCurrentIndex(0)
        self.change_type_material()

        # Hide useless widget
        self.in_epsr.hide()
        self.lf_epsr.hide()
        self.unit_epsr.hide()
        # Enable/Disable buttons
        self.blockSignals(True)
        self.set_save_needed(is_save_needed=is_save_needed)
        self.blockSignals(False)

        # Setup tab values losses
        if not isinstance(self.mat.mag.LossData, ImportMatrixVal):
            self.g_losses_import.setChecked(False)
        elif array_equal(self.mat.mag.LossData.value, array([[0], [0], [0]])):
            self.g_losses_import.setChecked(False)
        else:
            self.g_losses_import.setChecked(True)
        self.tab_values_losses.setWindowFlags(
            self.tab_values_losses.windowFlags() & ~Qt.WindowType.Dialog
        )
        self.tab_values_losses.title = self.g_losses_import.title()
        self.tab_values_losses.N_row_txt = "Nb of Line"
        self.tab_values_losses.shape_min = (None, 3)
        self.tab_values_losses.col_header = [
            "f [Hz]",
            "B [T]",
            "Loss [W/kg]",
        ]

        self.tab_values_losses.si_col.hide()
        self.tab_values_losses.in_col.hide()
        self.tab_values_losses.b_plot.hide()

        self.tab_values_losses.in_row.show()
        self.tab_values_losses.si_row.show()

        self.tab_values_losses.b_close.hide()
        self.tab_values_losses.b_import.setHidden(False)
        self.tab_values_losses.b_export.setHidden(False)

        # Matrix is save with 3 line in file .json and in object simu but in GUI it's display with 3 colum
        if isinstance(self.mat.mag.LossData, ImportMatrixXls):
            try:
                self.mat.mag.LossData = ImportMatrixVal(
                    value=self.mat.mag.LossData.get_data()
                )

            except Exception as e:
                logger = getLogger(GUI_LOG_NAME)
                logger.error(
                    "Unable to import losses from Excel for "
                    + str(self.mat.name)
                    + ":\n"
                    + str(e),
                )
                self.mat.mag.LossData = ImportMatrixVal(value=array([[0, 0, 0]]))
            self.tab_values_losses.data = transpose(self.mat.mag.LossData.get_data())
        elif not isinstance(self.mat.mag.LossData, ImportMatrixVal):
            self.mat.mag.LossData = ImportMatrixVal(value=array([[0], [0], [0]]))
            self.tab_values_losses.data = array([[0, 0, 0]])
        elif self.mat.mag.LossData.get_data() is not None:
            self.tab_values_losses.data = transpose(self.mat.mag.LossData.get_data())
        else:
            self.mat.mag.LossData = ImportMatrixVal(value=array([[0, 0, 0]]))
            self.tab_values_losses.data = array([[0], [0], [0]])

        self.tab_values_losses.update_widget()
        self.mat.mag.LossData.value = transpose(self.tab_values_losses.data)

    def set_name(self):
        """Signal to update the value of name according to the line edit.

        Parameters
        ----------
        self : DMatSetup
            A DMatSetup object
        """

        file_name = str(self.le_name.text())
        if file_name == self.init_name:
            return  # New name is the same as the previous one
        problem = self.problem()  # The material is saved with its new name
        if problem is not None:
            self.le_name.blockSignals(True)
            self.le_name.setText(self.init_name)
            self.le_name.blockSignals(False)
            QMessageBox().critical(self, self.tr("Error"), problem)
            return

        # Check that the user wants to rename the materials
        msg = self.tr(
            "Do you want to rename your material to "
            + file_name
            + " ?\nAll current modifications (if any) on the material will be saved."
        )
        reply = QMessageBox.question(
            self,
            self.tr("Renaming material"),
            msg,
            QMessageBox.StandardButton.Yes,
            QMessageBox.StandardButton.No,
        )
        self.qmessagebox_question = reply
        if reply == QMessageBox.StandardButton.No:
            # Revert name
            self.le_name.blockSignals(True)
            self.le_name.setText(self.init_name)
            self.le_name.blockSignals(False)
            return

        # Check that new name is correct (doesn't exist)
        filepath = join(dirname(self.mat.path), file_name + ".json")
        if isfile(filepath):
            QMessageBox().critical(
                self,
                self.tr("Error"),
                self.tr(
                    "A material with the name "
                    + file_name
                    + " already exist!\nPlease enter another name."
                ),
            )
            # Revert name
            self.le_name.blockSignals(True)
            self.le_name.setText(self.init_name)
            self.le_name.blockSignals(False)
            return

        # Update name and path
        self.mat.name = file_name
        self.le_name.setText(self.mat.name)
        self.mat.path = join(dirname(self.mat.path), file_name + ".json")
        self.set_save_needed(is_save_needed=False)
        self.materialToRename.emit()  # Update reference and treeview

    def set_save_needed(self, is_save_needed=True):
        """Set if there are unsaved modifications within the object.

        Parameters
        ----------
        self : DMatSetup
            A DMatSetup object
        is_save_needed : bool
            New value for is_save_needed
        """
        old = self.is_save_needed  # Keep old values

        self.is_save_needed = is_save_needed
        self.b_save.setEnabled(is_save_needed)
        self.b_cancel.setEnabled(is_save_needed)

        if is_save_needed != old:
            # Raise signal only if value is different
            getLogger(GUI_LOG_NAME).debug("DMatSetup: Sending saveNeededChanged")
            self.saveNeededChanged.emit()

    def set_table_values(self):
        """Signal to update the value of the table according to the table.

        Parameters
        ----------
        self :
            A DMatSetup object

        Returns
        -------
        None
        """
        if isinstance(self.mat.mag.BH_curve, ImportMatrixVal):
            if not array_equal(self.mat.mag.BH_curve.value, self.tab_values.get_data()):
                self.mat.mag.BH_curve.value = self.tab_values.get_data()
                self.set_save_needed(is_save_needed=True)
        elif isinstance(self.mat.mag.BH_curve, (ImportMatrixXls, ImportMatrix)):
            self.mat.mag.BH_curve = ImportMatrixVal(value=self.tab_values.get_data())
            self.set_save_needed(is_save_needed=True)

    def set_table_values_losses(self):
        """Signal to update the value of the table according to the table.

        Parameters
        ----------
        self :
            A DMatSetup object

        Returns
        -------
        None
        """
        if isinstance(self.mat.mag.LossData, ImportMatrixVal):
            # Three lines in the material, three columns in the table
            value = transpose(self.tab_values_losses.get_data())
            if not array_equal(self.mat.mag.LossData.value, value):
                self.mat.mag.LossData.value = value
                self.set_save_needed(is_save_needed=True)
        elif isinstance(self.mat.mag.LossData, (ImportMatrixXls, ImportMatrix)):
            self.mat.mag.LossData = ImportMatrixVal(
                value=transpose(self.tab_values_losses.get_data())
            )
            self.set_save_needed(is_save_needed=True)
