"""Step to setup the Machine dimension."""

from pyleecan._core.incomplete import set_empty
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.s_machine_dimension.ui_s_machine_dimension import (
    Ui_SMachineDimension,
)
from pyleecan.gui.utils.draft import Draft, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage
from pyleecan.machine.frame import Frame
from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.machine.shaft import Shaft

RADII = ("Rint", "Rext")
"""Radii of a lamination set on the page of the machine dimensions"""


class SMachineDimension(Ui_SMachineDimension, DraftPage):
    """Step to setup the Machine dimension.

    One draft for each object: stator (``draft``), rotor, shaft and frame. The shaft and the
    frame are added to the machine by their checkboxes, with their materials; their radii
    follow the ones of the rotor and of the stator.
    """

    # Information for the DMachineSetup nav
    step_name = "Machine Dimensions"
    """Name of the step in the navigation list"""
    image_widget = "img_machine"
    """Widget showing the schematics"""

    def __init__(self, machine, material_dict, is_stator=False):
        """Initialize the widget according to machine.

        Parameters
        ----------
        self : SMachineDimension
            A SMachineDimension widget
        machine : Machine
            current machine to edit
        material_dict: dict
            Materials dictionary (library + machine)
        is_stator : bool
            To adapt the GUI to set either the stator or the rotor
        """
        # Saving arguments
        self.machine = machine
        self.material_dict = material_dict
        self.is_stator = is_stator

        # Make sure that the Shaft/Frame is cleaned for External Rotor
        if not machine.rotor.is_internal or not has_width(machine.frame):
            machine.frame = None
        if not machine.rotor.is_internal or not has_diameter(machine.shaft):
            machine.shaft = None
        if not self.has_rotor_bore(machine.shaft is not None):
            # If there is no shaft, the rotor doesn't have internal radius
            machine.rotor.Rint = 0

        self.start(machine.stator)

    @classmethod
    def all_fields(cls):
        """Fields set by the user."""
        return RADII

    @staticmethod
    def check(machine):
        """Check that the current machine have all the needed field set.

        Parameters
        ----------
        machine : Machine
            Machine to check

        Returns
        -------
        error : str
            Error message (return None if no error)

        """
        try:
            # Check that everything is set
            stator, rotor = machine.stator, machine.rotor
            missing = [
                f"{label}.{name}"
                for label, lam in (("Stator", stator), ("Rotor", rotor))
                for name in RADII
                if getattr(lam, name) is None
            ]
            if missing:
                return missing_message(missing)
            if machine.shaft is not None and machine.shaft.mat_type is None:
                return "You must set the shaft material !"
            if machine.frame is not None and machine.frame.mat_type is None:
                return "You must set the frame material !"

            # Check that everything is set right
            if stator.Rext <= stator.Rint:
                return "The Stator can't have an internal radius greater than the external one !"
            if rotor.Rext <= rotor.Rint:
                return "The Rotor can't have an internal radius greater than the external one !"
            if rotor.is_internal and stator.Rint <= rotor.Rext:
                return "For Internal Rotor machine, you must have: Rotor.Rext < Stator.Rint !"
            if not rotor.is_internal and stator.Rext >= rotor.Rint:
                return "For External Rotor machine, you must have: Stator.Rext < Rotor.Rint !"
        except Exception as e:
            return str(e)

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        update = {
            name: lam.model_copy(update={key: getattr(draft.obj, key) for key in RADII})
            for name, lam, draft in (
                ("stator", self.machine.stator, self.draft),
                ("rotor", self.machine.rotor, self.rotor_draft),
            )
        }
        if self.g_shaft.isChecked() and self.rotor_draft.obj.Rint == 0:
            return "You must have Rotor.Rint > 0 with a shaft !"
        return self.check(self.machine.model_copy(update=update))

    def comp_output(self):
        """Update the airgap."""
        stator, rotor = self.draft.obj, self.rotor_draft.obj
        inner, outer = rotor.Rext, stator.Rint
        if not self.machine.rotor.is_internal:
            inner, outer = stator.Rext, rotor.Rint
        text = "?"
        if inner is not None and outer is not None:
            text = format((outer - inner) * 1000, ".6g") + " [mm]"
        self.out_airgap.setText(self.tr("Airgap magnetic width = ") + text)
        if rotor.Rint is not None and self.g_shaft.isChecked():
            Drsh = format(gui_option.unit.get_m(2 * rotor.Rint), ".4g")
            unit = gui_option.unit.get_m_name()
            self.out_Drsh.setText(f"{self.tr('Drsh = ')}{Drsh} [{unit}]")

    def get_image(self):
        """Name of the schematics to show."""
        mag = "_mag" if isinstance(self.machine.rotor, LamSlotMag) else ""
        if not self.machine.rotor.is_internal:
            return "Dim_Ext_Rotor" + mag
        shaft = "Shaft" if self.g_shaft.isChecked() else "No_Shaft"
        return f"Dim_In_Rotor_{shaft}{mag}"

    def get_object(self):
        """Object of the machine."""
        return self.machine.stator

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.out_airgap

    def has_rotor_bore(self, is_shaft):
        """True if the internal radius of the rotor has to be set."""
        return is_shaft or not self.machine.rotor.is_internal

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        machine = self.machine
        self.rotor_draft = Draft(machine.rotor, RADII)
        self.shaft_draft = Draft(machine.shaft or Shaft(Lshaft=None), ())
        # Frame starting at 0: its Rext is the width of the frame (Wfra)
        frame = Frame(Rint=0, Rext=0, Lfra=None)
        if machine.frame is not None:
            frame.Rext = machine.frame.comp_height_eq()
            frame.Lfra = machine.frame.Lfra
        self.frame_draft = Draft(frame, ("Rext",))
        if machine.frame is None:
            set_empty(self.frame_draft.obj, "Rext")
        self.drafts += [self.rotor_draft, self.shaft_draft, self.frame_draft]
        self.draft.labels = {name: "Stator." + name for name in RADII}
        self.rotor_draft.labels = {name: "Rotor." + name for name in RADII}
        self.frame_draft.labels = {"Rext": "Wfra"}

    def init_page(self):
        """Setup of the other widgets of the page."""
        for draft, name, widget in (
            (self.draft, "Rint", "SRint"),
            (self.draft, "Rext", "SRext"),
            (self.rotor_draft, "Rint", "RRint"),
            (self.rotor_draft, "Rext", "RRext"),
            (self.shaft_draft, "Lshaft", "Lshaft"),
            (self.frame_draft, "Rext", "Wfra"),
            (self.frame_draft, "Lfra", "Lfra"),
        ):
            edit = getattr(self, "lf_" + widget)
            self.add_field(
                draft,
                name,
                widget=widget,
                label=getattr(self, "in_" + widget),
                unit_label=getattr(self, "unit_" + widget),
                help_text=edit.toolTip() or getattr(self, "in_" + widget).text(),
            )

        # Materials
        self.w_mat_0.setText("Shaft Material")
        self.w_mat_1.setText("Frame Material")
        for widget in (self.w_mat_0, self.w_mat_1):
            widget.def_mat = "M400-50A"
            widget.saveNeeded.connect(self.draft_changed)

        # Adapt the GUI to the topology of the machine
        self.out_Drsh.hide()  # Never show Drsh, internal parameter
        self.g_shaft.setVisible(bool(self.machine.rotor.is_internal))
        self.g_frame.setVisible(bool(self.machine.rotor.is_internal))
        self.g_shaft.setChecked(self.machine.shaft is not None)
        self.g_frame.setChecked(self.machine.frame is not None)
        self.update_materials()
        self.g_shaft.toggled.connect(self.set_shaft)
        self.g_frame.toggled.connect(self.set_frame)

    def set_frame(self, is_checked):
        """Signal to add or remove the frame, according to g_frame."""
        self.frame_draft.errors.clear()
        for name in ("Rext", "Lfra"):  # To fill
            self.frame_draft.set(name, None)
        for name in ("Wfra", "Lfra"):
            self.float_fields[name].show_value()
        if is_checked:
            frame = Frame(Lfra=None)
            for name in (*RADII, "mat_type"):
                set_empty(frame, name)
            self.machine.frame = frame
        else:
            self.machine.frame = None
        self.update_materials()
        self.draft_changed()

    def set_object(self, obj):
        """Values of the machine set by the page."""
        machine = self.machine
        for name in RADII:
            set_value(machine.stator, name, getattr(obj, name))
            set_value(machine.rotor, name, getattr(self.rotor_draft.obj, name))
        if machine.shaft is not None:
            Rint = machine.rotor.Rint
            set_value(machine.shaft, "Drsh", None if Rint is None else 2 * Rint)
            machine.shaft.Lshaft = self.shaft_draft.obj.Lshaft
        if machine.frame is not None:
            Rint, Wfra = machine.stator.Rext, self.frame_draft.obj.Rext
            Rext = None if Rint is None or Wfra is None else Rint + Wfra
            set_value(machine.frame, "Rint", Rint)
            set_value(machine.frame, "Rext", Rext)
            machine.frame.Lfra = self.frame_draft.obj.Lfra

    def set_shaft(self, is_checked):
        """Signal to add or remove the shaft, according to g_shaft."""
        self.rotor_draft.errors.pop("Rint", None)
        if is_checked:
            shaft = self.shaft_draft.result()
            set_empty(shaft, "mat_type")  # Default one set by the widget
            set_empty(shaft, "Drsh")
            self.machine.shaft = shaft
            self.rotor_draft.set("Rint", None)  # To fill
        else:
            self.machine.shaft = None
            self.rotor_draft.set("Rint", 0)
        self.float_fields["RRint"].show_value()
        self.update_materials()
        self.draft_changed()

    def update_materials(self):
        """Lists of the materials of the shaft and frame of the machine."""
        for widget, obj in (
            (self.w_mat_0, self.machine.shaft),
            (self.w_mat_1, self.machine.frame),
        ):
            if obj is not None:
                widget.update_widget(
                    obj, "mat_type", self.material_dict, machine=self.machine
                )

    def update_page(self):
        """Show the state of the draft."""
        is_bore = self.has_rotor_bore(self.g_shaft.isChecked())
        self.rotor_draft.needed = RADII if is_bore else ("Rext",)
        self.frame_draft.needed = ("Rext",) if self.g_frame.isChecked() else ()
        self.lf_RRint.setEnabled(is_bore)
        super().update_page()


def has_width(frame):
    """True for a frame with a width."""
    if frame is None or frame.Rint is None or frame.Rext is None:
        return False
    return frame.comp_height_eq() != 0


def has_diameter(shaft):
    """True for a shaft with a diameter."""
    return shaft is not None and shaft.Drsh not in (None, 0)


def set_value(obj, name, value):
    """Set a field, possibly empty (unfinished machine)."""
    if value is None:
        set_empty(obj, name)
    else:
        setattr(obj, name, value)
