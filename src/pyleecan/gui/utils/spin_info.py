"""Limits and help text of the spinboxes, from the classes."""

from pyleecan._core.docstring_sections import description_text

MAX = 999999
"""Largest absolute value of a spin box"""


def set_spin_info(spin, cls, name, label=None):
    """Set the limits and the help text of a spinbox.

    Parameters
    ----------
    spin : QSpinBox
        Widget of the field
    cls : type
        Class with the field
    name : str
        Name of the field
    label : QWidget
        Other widget with the same help text
    """
    info = cls.model_fields[name]
    low, high = -MAX, MAX
    for item in info.metadata:
        low = getattr(item, "ge", low)
        high = getattr(item, "le", high)
    spin.setMinimum(int(low))
    spin.setMaximum(int(high))
    set_help(cls, name, spin, label)


def set_help(cls, name, *widgets):
    """Set the help text of widgets: the description of a field, without its unit (shown apart)."""
    text = description_text(cls.model_fields[name].description)
    for widget in widgets:
        if widget is not None:
            widget.setWhatsThis(widget.tr(text))
            widget.setToolTip(widget.tr(text))
