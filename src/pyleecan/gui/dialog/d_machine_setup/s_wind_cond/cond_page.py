"""Base of the pages to set a conductor, on a draft."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

from pyleecan._core.incomplete import set_empty
from pyleecan.gui.utils.draft import Draft, missing_fields, missing_message
from pyleecan.gui.utils.spin_info import set_spin_info
from pyleecan.gui.widgets.draft_page import DraftPage


class CondPage(DraftPage):
    """Page to set the conductor of a winding, and the length of its end winding."""

    if TYPE_CHECKING:
        # Widgets of the .ui files, for the type checkers
        in_Lewout: Any
        """Label of a field of the .ui file"""
        unit_Lewout: Any
        """Unit of a field of the .ui file"""
        g_ins: Any
        """Group box of the .ui file"""
        w_mat_0: Any
        """Widget of the .ui file"""
        w_mat_1: Any
        """Widget of the .ui file"""
        w_out: Any
        """Widget of the .ui file"""

    # Information for the combobox
    cond_type: Any = None
    """Conductor class of the page"""
    cond_name = None
    """Name of the conductor in the combobox"""
    strands: ClassVar[dict[str, str]] = {}
    """Numbers of strands: name of the spinbox of each field (si_X, in_X)"""
    single_image = None
    """Schematics with one strand"""
    insulation: tuple = ()
    """Fields of the insulation, not used without it"""
    strand_labels: ClassVar[dict[str, tuple[str, str]]] = {}
    """Name of the fields for the user: field, text with several strands, with one"""
    labels: ClassVar[dict[str, str]] = {}
    """Name of the other fields"""
    direct_fields = ("cond_mat", "ins_mat")
    """Fields set in the object of the machine, which the draft follows (materials)"""
    image_widget = "img_cond"
    """Widget showing the schematics"""

    def __init__(self, lamination=None, material_dict=None, machine=None):
        """Initialize the page according to the lamination.

        Parameters
        ----------
        lamination : Lamination
            current lamination to edit
        material_dict: dict
            Materials dictionary (library + machine)
        machine : Machine
            Machine holding the lamination (for the material library)
        """
        self.edited_lam: Any = lamination  # Possibly not finished
        self.material_dict = material_dict
        self.machine = machine
        winding = self.edited_lam.winding
        if not isinstance(winding.conductor, self.cond_type):
            winding.conductor = empty_cond(type(self))
        if winding.Lewout is None:
            winding.Lewout = 0
        self.start(winding.conductor)

    @classmethod
    def check(cls, lam):
        """Check that the conductor of a lamination is set and valid.

        Parameters
        ----------
        lam: LamSlotWind
            Lamination to check

        Returns
        -------
        error: str
            Error message (return None if no error)
        """
        cond = lam.winding.conductor
        names = [name for name in cls.fields if name not in cls.insulation]
        if getattr(cond, cls.insulation[0]) is not None and not is_single(cls, cond):
            names += cls.needed_insulation(cond)
        missing = missing_fields(cond, [*cls.strands, *names])
        missing += missing_fields(lam.winding, ["Lewout"])
        labels = get_labels(cls, cond)
        return missing_message([labels.get(name, name) for name in missing])

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return self.check(self.lam)

    def comp_output(self):
        """Update the output with the computed values."""
        self.w_out.comp_output()

    @property
    def cond(self):
        """Conductor being edited (draft)."""
        return self.draft.obj

    def get_image(self):
        """Name of the schematics to show."""
        return self.single_image if self.is_single() else self.image

    def get_object(self):
        """Object of the machine."""
        return self.edited_lam.winding.conductor

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.w_out

    def init_draft(self):
        """Values of the draft to set before the page shows them."""
        self.winding_draft = Draft(self.edited_lam.winding, ("Lewout",))
        self.drafts.append(self.winding_draft)

    def init_page(self):
        """Setup of the other widgets of the page."""
        self.add_field(
            self.winding_draft,
            "Lewout",
            label=self.in_Lewout,
            unit_label=self.unit_Lewout,
        )
        for name, spin in self.strands.items():
            widget = getattr(self, "si_" + spin)
            set_spin_info(widget, self.cond_type, name, getattr(self, "in_" + spin))
            widget.setValue(getattr(self.cond, name))
            widget.valueChanged.connect(self.set_strands)
        # Insulation
        is_ins = getattr(self.cond, self.insulation[0]) not in (None, 0)
        self.g_ins.setChecked(is_ins)
        if not is_ins:
            for name in self.insulation:
                self.float_fields[name].show_value(is_hidden=True)
        self.g_ins.toggled.connect(self.set_insulation)
        # Materials
        self.mat_widgets = (self.w_mat_0, self.w_mat_1)
        texts = ("Conductor material", "Insulator material")
        for widget, name, text, default in zip(
            self.mat_widgets,
            self.direct_fields,
            texts,
            ("Copper1", "Insulator1"),
            strict=True,
        ):
            widget.setText(text)
            widget.def_mat = default
            widget.setWhatsThis(text)
            widget.setToolTip(text)
            widget.update_widget(
                self.get_object(), name, self.material_dict, machine=self.machine
            )
            widget.saveNeeded.connect(self.draft_changed)

    def is_single(self):
        """True if the conductor has a single wire."""
        return is_single(type(self), self.cond)

    def is_wire_required(self):
        """True if the class needs a thickness (0: no insulation)."""
        return self.cond_type.model_fields["Wins_wire"].annotation is float

    @property
    def lam(self):
        """Lamination with the conductor being edited (the output is computed on it)."""
        update = {"conductor": self.cond, "Lewout": self.winding_draft.obj.Lewout}
        winding = self.edited_lam.winding.model_copy(update=update)
        return self.edited_lam.model_copy(update={"winding": winding})

    @classmethod
    def needed_insulation(cls, cond):
        """Fields to fill with an insulation."""
        return list(cls.insulation)

    def page_needed(self):
        """Fields to fill, according to the widgets too."""
        needed = [name for name in self.fields if name not in self.insulation]
        if self.g_ins.isChecked():
            needed += self.needed_insulation(self.cond)
        return tuple(needed)

    def set_insulation(self):
        """Signal to add or remove the insulation."""
        self.update_insulation()
        self.draft_changed()

    def set_object(self, obj):
        """Put the object in the machine."""
        winding = self.edited_lam.winding
        winding.conductor = obj
        Lewout = self.winding_draft.obj.Lewout
        if Lewout is None:
            set_empty(winding, "Lewout")
        else:
            winding.Lewout = Lewout

    def set_strands(self):
        """Signal to update the numbers of strands."""
        for name, spin in self.strands.items():
            self.draft.set(name, getattr(self, "si_" + spin).value())
        self.update_insulation()
        self.draft_changed()

    def update_insulation(self):
        """Values of the insulation in the draft: the ones of the widgets, if used."""
        for name in self.insulation:
            if name in self.page_needed():
                self.float_fields[name].read(force=True)
            else:
                self.draft.errors.pop(name, None)
                is_none = name != "Wins_wire" or not self.is_wire_required()
                self.draft.set(name, None if is_none else 0)

    def update_page(self):
        """Show the state of the draft."""
        labels = get_labels(type(self), self.cond)
        self.draft.labels = self.winding_draft.labels = labels
        for name in self.strand_labels:
            getattr(self, "in_" + name).setText(labels[name])
        text = "Conductor material" if self.is_single() else "Strand material"
        self.w_mat_0.setText(text)
        super().update_page()


def is_single(page, cond):
    """True if a conductor has one strand."""
    return all(getattr(cond, name) in (None, 1) for name in page.strands)


def get_labels(page, cond):
    """Name of the fields for the user."""
    index = 1 if is_single(page, cond) else 0
    labels = {name: texts[index] for name, texts in page.strand_labels.items()}
    return {**labels, **page.labels}


def empty_cond(page, cond_mat=None, ins_mat=None):
    """New conductor for a page, with the fields to fill empty.

    Parameters
    ----------
    page : type
        Page of the conductor
    cond_mat, ins_mat : Material
        Materials (None: default one, set by the page)

    Returns
    -------
    cond : Conductor
        New conductor
    """
    cond = page.cond_type()
    for name in page.fields:
        if name in getattr(page, "insulation", ()):
            is_none = page.cond_type.model_fields[name].annotation is not float
            setattr(cond, name, None if is_none else 0)
        else:
            set_empty(cond, name)
    set_empty(cond, "cond_mat")
    set_empty(cond, "ins_mat")
    if cond_mat is not None:
        cond.cond_mat = cond_mat
    if ins_mat is not None:
        cond.ins_mat = ins_mat
    return cond
