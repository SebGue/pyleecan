"""Base of the pages to set a pole, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage


class PolePage(SlotPage):
    """Page to set the slot of a salient pole (outputs in the .ui file)."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        g_output: Any
        """Group box of the .ui file"""
        out_tooth_width: Any
        """Output label of the .ui file"""
        out_Wlam: Any
        """Output label of the .ui file"""
        out_wind_surface: Any
        """Output label of the .ui file"""
        out_tot_surface: Any
        """Output label of the .ui file"""
        out_op_angle: Any
        """Output label of the .ui file"""
        out_slot_height: Any
        """Output label of the .ui file"""
        out_yoke_height: Any
        """Output label of the .ui file"""

    def comp_output(self):
        """Update the output with the computed values ("?" if the slot is not valid)."""
        unit = gui_option.unit
        lam = self.lamination
        self.out_tooth_width.hide()
        width = f"{unit.get_m(lam.Rext - lam.Rint):.4g} [{unit.get_m_name()}]"
        self.out_Wlam.setText(self.tr("Lamination width: ") + width)
        texts = {name: "?" for name in ("surface", "total", "angle", "slot", "yoke")}
        if self.check(lam) is None:
            slot = lam.slot
            m, m2 = unit.get_m_name(), unit.get_m2_name()
            texts = {
                "surface": f"{unit.get_m2(slot.comp_surface_active(lam=lam)):.4g} [{m2}]",
                "total": f"{unit.get_m2(slot.comp_surface(lam=lam)):.4g} [{m2}]",
                "angle": f"{slot.comp_angle_opening(lam=lam):.4g} [rad]",
                "slot": f"{unit.get_m(slot.comp_height(lam=lam)):.4g} [{m}]",
                "yoke": f"{unit.get_m(lam.comp_height_yoke()):.4g} [{m}]",
            }
        self.out_wind_surface.setText(self.tr("Winding surface: ") + texts["surface"])
        self.out_tot_surface.setText(self.tr("Total surface: ") + texts["total"])
        self.out_op_angle.setText(self.tr("Opening angle: ") + texts["angle"])
        self.out_slot_height.setText(self.tr("Slot height: ") + texts["slot"])
        self.out_yoke_height.setText(self.tr("Yoke height: ") + texts["yoke"])

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.g_output
