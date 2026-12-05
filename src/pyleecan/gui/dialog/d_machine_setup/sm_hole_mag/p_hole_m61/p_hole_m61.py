from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    OUT_MAGNET,
    OUT_SURFACE,
    HolePage,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m61.ui_p_hole_m61 import (
    Ui_PHoleM61,
)
from pyleecan.slot.hole_m61 import HoleM61


class PHoleM61(Ui_PHoleM61, HolePage):
    """Page to set the Hole Type 61."""

    # Information for WHoleMag
    hole_name = "Hole Type 61"
    """Name of the hole in the combobox"""
    hole_type = HoleM61
    """Hole class of the page"""
    fields = ("W0", "W1", "W2", "W3", "H0", "H1", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    mats: ClassVar[dict[str, str]] = {
        "w_mat_4": "mat_void",
        "w_mat_0": "magnet_0",
        "w_mat_1": "magnet_1",
        "w_mat_2": "magnet_2",
        "w_mat_3": "magnet_3",
    }
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = (
        OUT_SURFACE,
        OUT_MAGNET,
    )
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
    empty_image = "HoleM61_empty_int_rotor"
    """Schematics of the hole without magnet"""

    @classmethod
    def needed_fields(cls, obj):
        """Fields to fill, which can depend on the value of others."""
        unused = ("W1", "W2") if obj.magnet_0 is None else ()  # Size of the magnets
        return tuple(name for name in cls.fields if name not in unused)
