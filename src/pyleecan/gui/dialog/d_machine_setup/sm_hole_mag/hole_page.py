"""Base of the pages to set a hole, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from functools import partial
from math import isfinite

from numpy import pi

from pyleecan._core.errors import SlotCheckError
from pyleecan._core.incomplete import incomplete_object, set_empty
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag import DEFAULT_MAG_MAT
from pyleecan.gui.utils.draft import missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage
from pyleecan.machine.machine_syrm import MachineSyRM
from pyleecan.machine.magnet import Magnet

# Outputs of the pages: widget, label, unit, value
OUT_SURFACE = (
    "out_slot_surface",
    "Hole surface",
    "m2",
    lambda hole, lam: hole.comp_surface(lam=lam),
)
"""Output of the hole pages: surface of the hole (widget, label, unit, function)"""
OUT_MAGNET = (
    "out_magnet_surface",
    "Magnet surface",
    "m2",
    lambda hole, lam: hole.comp_surface_magnets(lam=lam),
)
"""Output of the hole pages: surface of the magnets (widget, label, unit, function)"""
OUT_ALPHA = ("out_alpha", "alpha", "rad", lambda hole, lam: hole.comp_alpha(lam=lam))
"""Output of the hole pages: angular width of the hole (widget, label, unit, function)"""


class HolePage(DraftPage):
    """Page to set a hole.

    The magnets are not drafts: their widgets only have valid values.
    """

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        g_output: Any
        """Group box of the .ui file"""

    # Information for WHoleMag
    hole_name = None
    """Name of the hole in the combobox"""
    hole_type = None
    """Hole class of the page"""
    mats = {}
    """Material set by each widget: mat_void, or the one of magnet_X"""
    outputs = ()
    """Outputs of the page: (widget, label, unit, function of the hole and lamination)"""
    direct_fields = ("Zh", "mat_void")
    """Fields set in the object of the machine, which the draft follows: the material, Zh (set by SMHoleMag)"""
    empty_image = None
    """Schematics of the hole without magnet"""

    def __init__(self, hole=None, material_dict=None, lam=None, machine=None):
        """Initialize the page according to the hole.

        Parameters
        ----------
        self : HolePage
            A HolePage widget
        hole : Hole
            Hole to edit
        material_dict: dict
            Materials dictionary (library + machine)
        lam : LamHole
            Lamination with the hole
        machine : Machine
            Machine of the lamination, whose materials can be edited
        """
        self.edited_hole = hole
        self.lam: Any = lam  # Possibly not finished
        self.material_dict = material_dict
        self.machine = machine
        self.start(hole)

    def check(self):
        """Message of what is wrong in the hole being edited (None if it is valid)."""
        return self.find_problem()

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return self.check_hole(self.hole, self.lamination)

    @classmethod
    def check_hole(cls, hole, lam):
        """Check that a hole is set and valid.

        Parameters
        ----------
        hole : Hole
            Hole to check
        lam : LamHole
            Lamination with the hole

        Returns
        -------
        error : str
            Error message (return None if no error)
        """
        missing = missing_message(missing_fields(hole, cls.needed_fields(hole)))
        if missing:
            return missing
        try:
            hole.check(lam=lam)
            surface = hole.comp_surface(lam=lam)
        except SlotCheckError as error:
            return str(error)
        except Exception as error:  # Values without geometry
            return "Unable to compute the hole: " + str(error)
        if not isfinite(surface):
            return "Unable to compute the hole: no geometry with these values"
        return None

    def comp_output(self):
        """Update the output with the computed values."""
        unit = gui_option.unit
        is_valid = self.find_problem() is None
        lam = self.lamination
        for widget, label, kind, compute in self.outputs:
            text = "?"
            try:
                if is_valid:
                    value = compute(self.hole, lam)
                    if kind == "m2":
                        text = f"{unit.get_m2(value):.4g} [{unit.get_m2_name()}]"
                    elif kind == "m":
                        text = f"{unit.get_m(value):.4g} [{unit.get_m_name()}]"
                    else:
                        text = f"{value:.4g} [rad] ({value * 180 / pi:.4g}°)"
            except Exception:  # Not an error of the hole
                text = "?"
            getattr(self, widget).setText(f"{label}: {text}")

    def get_image(self):
        """Name of the schematics to show."""
        return self.image if self.has_magnet() else self.empty_image

    def get_object(self):
        """Object of the machine."""
        return self.edited_hole

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.g_output

    def has_magnet(self):
        """False if there is no magnet to set (SyRM)."""
        return getattr(self.hole, "magnet_0", None) is not None

    @property
    def hole(self):
        """Hole being edited (draft)."""
        return self.draft.obj

    def init_page(self):
        """Setup of the other widgets of the page."""
        for widget, name in self.mats.items():
            w_mat = getattr(self, widget)
            w_mat.setText(name)
            w_mat.is_hide_button = True
            if name == "mat_void":
                w_mat.def_mat = "Air"
                self.mat_widgets = (w_mat,)
                self.update_mat(w_mat, name)
                w_mat.saveNeeded.connect(self.draft_changed)
            else:
                w_mat.def_mat = DEFAULT_MAG_MAT
                w_mat.saveNeeded.connect(self.saveNeeded)
                if self.has_magnet():
                    self.update_mat(w_mat, name)
                else:
                    w_mat.hide()

    @property
    def lamination(self):
        """Lamination with the hole being edited."""
        holes = [self.hole if hole is self.edited_hole else hole for hole in self.lam.hole]
        return self.lam.model_copy(update={"hole": holes})

    def set_object(self, obj):
        """Replace the hole of the lamination."""
        for ii, hole in enumerate(self.lam.hole):
            if hole is self.edited_hole:
                self.lam.hole[ii] = obj
                self.edited_hole = obj
                return

    def update_mat(self, w_mat, name):
        """List of the materials (the default one is set if there is none)."""
        obj, attribute = self.get_object(), name
        if name != "mat_void":
            obj, attribute = getattr(self.hole, name), "mat_type"
        w_mat.update_widget(obj, attribute, self.material_dict, machine=self.machine)


def empty_magnet():
    """New magnet of a hole, whose material and length are set after."""
    # Parallel: what FEMM used for the magnets without type (v1 GUI)
    magnet = Magnet(type_magnetization=1, Lmag=None)
    set_empty(magnet, "mat_type")
    return magnet


def empty_hole(page, Zh=None, magnet=None):
    """New hole for a page, with the fields to fill empty.

    Parameters
    ----------
    page : type
        Page of the hole
    Zh : int
        Number of holes
    magnet : Magnet
        First magnet, copied (None: no magnet in the hole)

    Returns
    -------
    hole : Hole
        New hole
    """
    hole = incomplete_object(page.hole_type)
    for name in getattr(page, "fields", ()):
        set_empty(hole, name)
    if Zh is None:
        set_empty(hole, "Zh")
    else:
        hole.Zh = Zh
    if "mat_void" in getattr(page, "mats", {}).values():
        set_empty(hole, "mat_void")  # Default one set by the page
    for name in hole.__class__.model_fields:
        if name.startswith("magnet_") and name[7:].isdigit():
            setattr(hole, name, None if magnet is None else empty_magnet())
    if magnet is not None and "magnet_0" in type(hole).model_fields:
        hole.magnet_0 = magnet.model_copy()
    return hole


def first_magnet(hole):
    """First magnet of a hole, a new one if it has none."""
    magnet = getattr(hole, "magnet_0", None)
    if magnet is None:
        magnets = getattr(hole, "magnet_dict", None) or {}
        magnet = magnets.get("magnet_0")
    return magnet if magnet is not None else empty_magnet()


class MagnetsPage(HolePage):
    """Page of a hole whose magnets can be removed (checkboxes is_magnet_X)."""

    magnet_fields = ()
    """Fields not used without magnet (SyRM)"""

    def has_magnet(self):
        """True if the holes of the machine can have magnets."""
        return not isinstance(self.machine, MachineSyRM)

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        if not self.has_magnet():
            for name in self.magnet_fields:
                if getattr(self.hole, name) != 0:
                    self.draft.set(name, 0)

    def init_page(self):
        """Setup of the other widgets of the page."""
        super().init_page()
        if not self.has_magnet():
            for name in self.magnet_fields:
                getattr(self, "lf_" + name).setEnabled(False)
        for widget, name in self.mats.items():
            if name == "mat_void":
                continue
            check = getattr(self, "is_" + name)
            check.setChecked(getattr(self.hole, name) is not None)
            getattr(self, widget).setEnabled(check.isChecked())
            check.toggled.connect(partial(self.set_magnet, widget, name))

    def set_magnet(self, widget, name, is_checked):
        """Signal to add or remove a magnet."""
        self.draft.set(name, empty_magnet() if is_checked else None)
        w_mat = getattr(self, widget)
        w_mat.setEnabled(is_checked)
        self.update_mat(w_mat, name)
        if is_checked and getattr(self.hole, name).mat_type is None:
            w_mat.c_mat_type.setCurrentIndex(0)  # No default material in the library
        self.draft_changed()
