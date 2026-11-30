from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.cond_page import CondPage
from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.p_cond_type11.ui_p_cond_type11 import (
    Ui_PCondType11,
)
from pyleecan.machine.cond_type11 import CondType11


class PCondType11(Ui_PCondType11, CondPage):
    """Page to set the Conductor Type 11"""

    # Information for SWindCond combobox
    cond_type = CondType11
    cond_name = "Form wound"
    fields = ("Wwire", "Hwire", "Wins_wire")
    strands = {"Nwppc_tan": "Nwpc1_tan", "Nwppc_rad": "Nwpc1_rad"}
    insulation = ("Wins_wire",)
    image = "Cond11"
    single_image = "Cond11_single"
    strand_labels = {
        "Wwire": ("Strand width", "Conductor width"),
        "Hwire": ("Strand height", "Conductor height"),
    }
    labels = {
        "Nwppc_tan": "Strands in tangential direction",
        "Nwppc_rad": "Strands in radial direction",
        "Wins_wire": "Insulator thickness",
        "Lewout": "End winding length",
    }
