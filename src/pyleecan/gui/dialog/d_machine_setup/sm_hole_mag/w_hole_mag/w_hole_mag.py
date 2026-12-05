"""Widget to Setup a single Hole in a list."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QWidget

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    HolePage,
    empty_hole,
    first_magnet,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m50.p_hole_m50 import PHoleM50
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m51.p_hole_m51 import PHoleM51
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m52.p_hole_m52 import PHoleM52
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m52r.p_hole_m52r import PHoleM52R
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m53.p_hole_m53 import PHoleM53
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m54.p_hole_m54 import PHoleM54
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m57.p_hole_m57 import PHoleM57
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m58.p_hole_m58 import PHoleM58
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m60.p_hole_m60 import PHoleM60
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m61.p_hole_m61 import PHoleM61
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m62.p_hole_m62 import PHoleM62
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m63.p_hole_m63 import PHoleM63
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_ud.p_hole_ud import PHoleMUD
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.w_hole_mag.ui_w_hole_mag import Ui_WHoleMag


WIDGET_LIST = [
    PHoleM50,
    PHoleM51,
    PHoleM52,
    PHoleM52R,
    PHoleM53,
    PHoleM54,
    PHoleM57,
    PHoleM58,
    PHoleM60,
    PHoleM61,
    PHoleM62,
    PHoleM63,
    PHoleMUD,
]
"""Pages of the hole types, in the order of the combobox"""


class WHoleMag(Ui_WHoleMag, QWidget):
    """Widget to Setup a single Hole in a list."""

    if TYPE_CHECKING:
        # Page of the hole (of WIDGET_LIST), for the type checkers
        w_hole: Any
        """Page of the hole (of WIDGET_LIST)"""

    # Signal to DMachineSetup to know that the save popup is needed
    saveNeeded = Signal()
    """Signal: the machine changed (to save)"""

    def __init__(self, parent, is_mag, index, material_dict):
        """Initialize the GUI according to lamination.

        Parameters
        ----------
        self : WHoleMag
            A WHoleMag object
        parent :
            A parent object containing the lamination (LamHole) to edit
        is_mag : bool
            False: no magnet in the Hole (for the SyRM)
        index : int
            Index of the hole to edit
        material_dict: dict
            Materials dictionary (library + machine)
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)

        self.is_stator = False
        self.obj = parent.obj
        self.index = index
        self.is_mag = is_mag
        self.machine = parent.machine
        self.material_dict = material_dict

        # Adapt the GUI to the current machine: no magnet in PHoleM54
        self.wid_list = [wid for wid in WIDGET_LIST if not is_mag or wid is not PHoleM54]
        self.type_list = [wid.hole_type for wid in self.wid_list]
        self.name_list = [wid.hole_name for wid in self.wid_list]

        # Avoid erase all the parameters when navigating though the holes
        self.previous_hole = dict()
        for hole_type in self.type_list:
            self.previous_hole[hole_type] = None

        # Fill the combobox with the available hole
        self.c_hole_type.clear()
        for hole in self.name_list:
            self.c_hole_type.addItem(hole)
        self.c_hole_type.setCurrentIndex(
            self.type_list.index(type(self.obj.hole[index]))
        )

        # Regenerate the pages with the new values
        self.w_hole.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_hole.deleteLater()
        self.w_hole = self.wid_list[self.c_hole_type.currentIndex()](
            hole=self.obj.hole[index],
            material_dict=self.material_dict,
            lam=self.obj,
            machine=parent.machine,
        )
        self.w_hole.saveNeeded.connect(self.emit_save)
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_hole)
        self.main_layout.insertWidget(1, self.w_hole)

        # Connect the slot
        self.c_hole_type.currentIndexChanged.connect(self.set_hole_type)

    def apply_draft(self):
        """Put the hole being edited in the lamination, even if it is not finished."""
        if isinstance(self.w_hole, HolePage):
            self.w_hole.apply_draft()

    def emit_save(self):
        """Send a saveNeeded signal to the DMachineSetup."""
        self.saveNeeded.emit()

    def get_index(self):
        """Index of the hole being edited (the ones before it can be removed)."""
        hole = self.w_hole.hole
        if isinstance(self.w_hole, HolePage):
            hole = self.w_hole.edited_hole
        return next(ii for ii, item in enumerate(self.obj.hole) if item is hole)

    def problem(self):
        """Message of what is wrong in the hole being edited (None if it is valid)."""
        if isinstance(self.w_hole, HolePage):
            return self.w_hole.problem()
        return self.w_hole.check()

    def set_hole_type(self, c_index):
        """Initialize self.obj with the hole corresponding to index.

        Parameters
        ----------
        self : WHoleMag
            A WHoleMag object
        c_index : int
            Index of the selected hole type in the combobox
        """

        # Save the hole
        self.apply_draft()
        self.index = self.get_index()
        hole = self.obj.hole[self.index]
        self.previous_hole[type(hole)] = hole

        # Call the corresponding constructor
        Zh = hole.Zh
        if self.previous_hole[self.type_list[c_index]] is None:
            # No previous hole of this type
            self.obj.hole[self.index] = empty_hole(
                self.wid_list[c_index],
                Zh=Zh,
                magnet=first_magnet(hole) if self.is_mag else None,
            )
        else:  # Load the previous hole of this type
            self.obj.hole[self.index] = self.previous_hole[self.type_list[c_index]]

        # Update the GUI
        self.w_hole.hide()  # Deleted by Qt (no garbage collection crash)
        self.w_hole.deleteLater()
        self.w_hole = self.wid_list[c_index](
            hole=self.obj.hole[self.index],
            material_dict=self.material_dict,
            lam=self.obj,
            machine=self.machine,
        )
        self.w_hole.saveNeeded.connect(self.emit_save)
        # Refresh the GUI
        self.main_layout.removeWidget(self.w_hole)
        self.main_layout.insertWidget(1, self.w_hole)

        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()
