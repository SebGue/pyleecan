"""Base of the pages to set a slot with a magnet, or a notch, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage


class MagPage(SlotPage):
    """Page to set a slot with a magnet (widget w_mag), or a notch.

    The magnet is not a draft: its widgets only have valid values.
    """

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        w_mag: Any
        """Widget of the .ui file"""

    notch_name = None
    """Name for the combobox of the notches (None: not a notch)"""
    notch_image = None
    """Schematics of the notch, without _int_rotor or _ext_stator"""

    def get_image(self):
        """Name of the schematics to show."""
        if self.is_notch:
            return self.side_image(self.notch_image)
        return super().get_image()

    def init_page(self):
        """Setup of the other widgets of the page."""
        if self.is_notch:
            self.w_mag.hide()
        else:
            self.w_mag.update_widget(
                self.edited_lamination, self.material_dict, machine=self.machine
            )
        self.w_mag.saveNeeded.connect(self.saveNeeded)

    def side_image(self, name):
        """Name of a schematics for the side of the notch."""
        is_internal = self.edited_lamination.is_internal
        return name + ("_int_rotor" if is_internal else "_ext_stator")


class KeyPage(MagPage):
    """Page to set a slot with a magnet, or a notch which can have a key of the size of the
    magnet (W1, H1)."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        g_key: Any
        """Group box of the .ui file"""
        w_key_mat: Any
        """Widget of the .ui file"""

    key_image = None
    """Schematics of the notch with a key, without _int_rotor or _ext_stator"""

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        if self.is_notch and self.notch_obj.key_mat is None:
            self.clear_key()

    def init_page(self):
        """Setup of the other widgets of the page."""
        super().init_page()
        self.g_key.setVisible(self.is_notch)
        if not self.is_notch:
            return
        self.g_key.setChecked(self.notch_obj.key_mat is not None)
        self.w_key_mat.setText("Key Material")
        self.w_key_mat.def_mat = "Steel1"
        self.update_key()
        self.g_key.toggled.connect(self.set_key)
        self.w_key_mat.saveNeeded.connect(self.saveNeeded)

    def clear_key(self):
        """No key: W1 and H1 are not used."""
        for name in ("W1", "H1"):
            self.draft.errors.pop(name, None)
            if getattr(self.slot, name) != 0:
                self.draft.set(name, 0)

    def update_key(self):
        """Widgets of the key."""
        is_key = self.g_key.isChecked()
        if is_key:
            self.w_key_mat.update_widget(self.notch_obj, "key_mat", self.material_dict)
        for name in ("W1", "H1"):
            self.float_fields[name].show_value(is_hidden=not is_key)
            for widget in ("lf_", "in_", "unit_"):
                widget = getattr(self, widget + name, None)
                if widget is not None:
                    widget.setEnabled(is_key)
            if name in self.unit_combos:
                getattr(self, f"c_{name}_unit").setEnabled(is_key)
        self.w_key_mat.setEnabled(is_key)

    def set_key(self, is_checked):
        """Signal to add or remove the key."""
        if is_checked:
            for name in ("W1", "H1"):  # To fill
                self.draft.set(name, None)
        else:
            self.notch_obj.key_mat = None
            self.clear_key()
        self.update_key()
        self.draft_changed()

    def get_image(self):
        """Name of the schematics to show."""
        if self.is_notch and self.g_key.isChecked():
            return self.side_image(self.key_image)
        return super().get_image()
