from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.cond_page import CondPage
from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.p_cond_type11.ui_p_cond_type11 import (
    Ui_PCondType11,
)
from pyleecan.machine.cond_type11 import CondType11


class PCondType11(Ui_PCondType11, CondPage):
    """Page to set the Conductor Type 11."""

    # Information for SWindCond combobox
    cond_type = CondType11
    """Conductor class of the page"""
    cond_name = "Form wound"
    """Name of the conductor in the combobox"""
    fields = ("Wwire", "Hwire", "Wins_wire")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    strands: ClassVar[dict[str, str]] = {"Nwppc_tan": "Nwpc1_tan", "Nwppc_rad": "Nwpc1_rad"}
    """Numbers of strands: name of the spinbox of each field (si_X, in_X)"""
    insulation = ("Wins_wire",)
    """Fields of the insulation, not used without it"""
    image = "Cond11"
    """Schematics (None: the one of the .ui file)"""
    single_image = "Cond11_single"
    """Schematics with one strand"""
    strand_labels: ClassVar[dict[str, tuple[str, str]]] = {
        "Wwire": ("Strand width", "Conductor width"),
        "Hwire": ("Strand height", "Conductor height"),
    }
    """Name of the fields for the user: field, text with several strands, with one"""
    labels: ClassVar[dict[str, str]] = {
        "Nwppc_tan": "Strands in tangential direction",
        "Nwppc_rad": "Strands in radial direction",
        "Wins_wire": "Insulator thickness",
        "Lewout": "End winding length",
    }
    """Name of the other fields"""
