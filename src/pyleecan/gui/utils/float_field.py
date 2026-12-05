"""Link between a FloatEdit and a field of a draft."""

from pyleecan._core.docstring_sections import description_text, description_unit
from pyleecan.gui import gui_option

ERROR_STYLE = "QLineEdit { border: 2px solid #d03030; }"
"""Style of a field whose value is refused (red border)"""
MISSING_STYLE = "QLineEdit { border: 2px solid #e0a030; }"
"""Style of a field which is needed and empty (orange border)"""


class FloatField:
    """FloatEdit editing a field of a draft.

    Unit, help text and limits come from the class. The errors are shown on the widget.
    """

    def __init__(
        self,
        draft,
        name,
        edit,
        label=None,
        unit_label=None,
        unit=None,
        help_text=None,
    ):
        """Fill the widgets with the field.

        Parameters
        ----------
        draft : Draft
            Draft to edit
        name : str
            Name of the field
        edit : FloatEdit
            Widget to edit it
        label : QLabel
            Label of the name
        unit_label : QLabel
            Label of the unit
        unit : str
            Unit of the widget ("m", "rad", "deg"), when the class has several ones
            (default: the one of the class)
        help_text : str
            Help (default: the description of the field)
        """
        self.draft = draft
        self.name = name
        self.is_missing_shown = False
        self.edit = edit
        info = type(draft.obj).model_fields[name]
        self.edit.unit = unit or description_unit(info.description)
        if unit_label is not None and self.edit.unit == "m":
            unit_label.setText(f"[{gui_option.unit.get_m_name()}]")
        limits = self._limits(info)
        # tr of the page, whose translation files have the help texts
        text = help_text or edit.parentWidget().tr(description_text(info.description))
        self.help = "\n".join(line for line in (text, limits) if line)
        for widget in (edit, label):
            if widget is not None:
                widget.setWhatsThis(self.help)
                widget.setToolTip(self.help)
        self.show_value()

    def read(self, force=False):
        """Put the value of the widget in the draft, if the user changed it (a value not
        edited is not rounded to the digits of the widget).

        Returns
        -------
        bool
            True if the draft changed
        """
        if self.edit.text() == self._shown and not force:
            return False
        value = self.edit.value()  # Corrects the text too ("," for ".")
        self._shown = self.edit.text()
        if value is None and self._shown != "":
            message = f'{self.name}: "{self._shown}" is not a number'
            self.draft.set_error(self.name, message)
        else:
            self.draft.set(self.name, value)
        self.show_state()
        return True

    def show_state(self):
        """Show on the widget that the field is missing or wrong."""
        error = self.draft.errors.get(self.name)
        if error:
            style = ERROR_STYLE
        elif self.is_missing_shown and self.name in self.draft.missing:
            style = MISSING_STYLE
        else:
            style = ""
        self.edit.setStyleSheet(style)
        self.edit.setToolTip(f"{error}\n{self.help}" if error else self.help)

    def show_value(self, is_hidden=False):
        """Put the value of the draft in the widget (is_hidden: value not used, not shown)."""
        self.edit.setValue(None if is_hidden else getattr(self.draft.obj, self.name))
        self._shown = self.edit.text()
        self.show_state()

    def _limits(self, info):
        """Text of the limits, in the unit of the widget."""
        label = self.draft.labels.get(self.name, self.name)
        texts = []
        for item in info.metadata:
            for key, sign in (("ge", ">="), ("gt", ">"), ("le", "<="), ("lt", "<")):
                value = getattr(item, key, None)
                if value is not None:
                    if self.edit.unit == "m":
                        value = gui_option.unit.get_m(value)
                    texts.append(f"{label} {sign} {value:g}")
        return ", ".join(texts)
