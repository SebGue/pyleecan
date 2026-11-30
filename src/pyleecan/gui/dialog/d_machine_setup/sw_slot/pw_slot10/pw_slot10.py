from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QWidget

from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot10.ui_pw_slot10 import Ui_PWSlot10
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.gui.resources import pixmap_dict
from pyleecan.slot.slot_w10 import SlotW10

H1_UNITS = ("m", "rad", "deg")
"""Units of the combobox c_H1_unit"""


class PWSlot10(Ui_PWSlot10, SlotPage):
    """Page to set the Slot Type 10"""

    # Information for Slot combobox
    slot_name = "Slot Type 10"
    slot_type = SlotW10
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")

    def __init__(self, lamination=None, material_dict=None):
        """Initialize the widget according to lamination

        Parameters
        ----------
        self : PWSlot10
            A PWSlot10 widget
        lamination : Lamination
            current lamination to edit
        material_dict: dict
            Materials dictionary (library + machine)
        """

        # Build the interface according to the .ui file
        QWidget.__init__(self)
        self.setupUi(self)
        self.material_dict = material_dict

        # Update the unit combobox with the current m unit name
        index = 1 if lamination.slot.H1_is_rad else 0
        self.c_H1_unit.clear()
        self.c_H1_unit.addItems(
            ["[" + gui_option.unit.get_m_name() + "]", "[rad]", "[°]"]
        )
        self.c_H1_unit.setCurrentIndex(index)

        self.set_draft(lamination, units={"H1": H1_UNITS[index]})

        # Wedge setup
        self.g_wedge.setChecked(self.slot.wedge_mat is not None)
        self.w_wedge_mat.setText("Wedge Material")
        if lamination.mat_type is not None and lamination.mat_type.name not in [
            "",
            None,
        ]:
            self.w_wedge_mat.def_mat = lamination.mat_type.name
        else:
            self.w_wedge_mat.def_mat = "M400-50A"
        self.update_wedge()

        # Display the main output of the slot (surface, height...)
        self.update_page()

        # Connect the signal
        self.c_H1_unit.currentIndexChanged.connect(self.set_H1_unit)
        self.g_wedge.toggled.connect(self.set_wedge)
        self.w_wedge_mat.saveNeeded.connect(self.set_wedge)

    def update_wedge(self):
        """Show the wedge of the draft"""
        if self.g_wedge.isChecked():
            name = "SlotW10_wedge_full_ext_stator"
            # Sets the default material if there is none
            self.w_wedge_mat.update(self.slot, "wedge_mat", self.material_dict)
        else:
            name = "SlotW10_wind_ext_stator"
        self.img_slot.setPixmap(QPixmap(pixmap_dict[name]))

    def set_wedge(self):
        """Setup the slot wedge according to the GUI"""
        if not self.g_wedge.isChecked():
            self.draft.set("wedge_mat", None)
        self.update_wedge()
        self.draft.is_edited = True  # wedge_mat is set by w_wedge_mat
        self.draft_changed()

    def set_H1_unit(self, index):
        """Signal to update the unit of H1 according to the combobox

        Parameters
        ----------
        self : PWSlot10
            A PWSlot10 object
        index : int
            Current index of the combobox
        """
        self.draft.set("H1_is_rad", index > 0)
        field = self.float_fields["H1"]
        field.edit.unit = H1_UNITS[index]
        field.read(force=True)  # Same text, other value
        self.draft_changed()
