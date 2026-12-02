from typing import Any

from PySide6.QtCore import QSize, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QGroupBox,
    QLabel,
    QListView,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_mat_lib.w_mat_select.w_mat_select_v import WMatSelectV


class WWSlotMag(QGroupBox):
    """Setup of QGroupBox for output for Winding Slot"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""

    def __init__(self, parent=None):
        """Initialize the widget"""

        QGroupBox.__init__(self, parent)

        self.lamination: Any = None  # lamination object to edit

        # Set main widget
        self.setTitle(self.tr("Magnet"))
        self.setMinimumSize(QSize(200, 0))
        self.setObjectName("g_magnet")
        self.main_layout = QVBoxLayout(self)
        self.main_layout.setObjectName("layout")

        # The widget is composed object in a vertical layout
        self.in_type_magnetization = QLabel(self)
        self.in_type_magnetization.setObjectName("type_magnetization")
        self.main_layout.addWidget(self.in_type_magnetization)
        self.in_type_magnetization.setText("Magnetization Type")

        self.c_type_magnetization = QComboBox(self)
        self.c_type_magnetization.setObjectName("c_type_magnetization")
        self.main_layout.addWidget(self.c_type_magnetization)

        self.c_type_magnetization.addItem("Radial")
        self.c_type_magnetization.addItem("Parallel")
        self.c_type_magnetization.addItem("HallBach")

        self.w_mat = WMatSelectV(self)
        self.w_mat.setObjectName("w_mat")
        self.main_layout.addWidget(self.w_mat)

        self.c_type_magnetization.currentIndexChanged.connect(
            self.set_type_magnetization
        )

    def set_type_magnetization(self, index):
        """Signal to update the type of magnetization"""
        self.lamination.magnet.type_magnetization = index

        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def update_widget(self, lamination, material_dict, machine=None):
        """Show the magnet of a lamination"""
        self.lamination = lamination
        self.material_dict = material_dict
        self.machine = machine

        self.w_mat.setText("Magnet Material")
        self.w_mat.def_mat = "MagnetPrius"
        self.w_mat.update_widget(lamination.magnet, "mat_type", self.material_dict, machine=self.machine)

        if lamination.magnet.type_magnetization is None:
            lamination.magnet.type_magnetization = 0
        self.c_type_magnetization.setCurrentIndex(lamination.magnet.type_magnetization)

        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()
