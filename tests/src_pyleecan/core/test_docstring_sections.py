"""Field descriptions read from the Attributes section of the class docstrings (no source needed)."""

import inspect

import pytest

from pyleecan._core.docstring_sections import attribute_descriptions, section_span
from pyleecan.slot.slot_w11 import SlotW11


def test_section_span():
    lines = [
        "Title",
        "",
        "Attributes",
        "----------",
        "a : int",
        "",
        "Notes",
        "-----",
        "x",
    ]
    assert section_span(lines, "Attributes") == (2, 6)
    assert section_span(lines, "Notes") == (6, 9)
    assert section_span(lines, "Returns") == (None, None)


def test_attribute_descriptions():
    """Description line of each field; not the line of the unit, default and limits"""
    doc = """Title

    Attributes
    ----------
    a : float
        Width of a

        Unit: m; Minimum: 0
    b : int
        Default: 2
    c : str or None
        Name : of c,
        on two lines

    Notes
    -----
    d : int
        Not a field
    """
    assert attribute_descriptions(doc) == {
        "a": "Width of a",
        "b": "",
        "c": "Name : of c, on two lines",
    }
    assert attribute_descriptions("Title") == {}
    assert attribute_descriptions(None) == {}


def test_descriptions_of_the_classes():
    """Own and inherited fields"""
    assert SlotW11.model_fields["W0"].description == "Slot isthmus width."
    assert SlotW11.model_fields["Zs"].description == "slot number"  # Field of Slot


def test_descriptions_without_source():
    """A class whose module source cannot be read (executable): descriptions from __doc__"""
    code = '''
from pyleecan._core.pyleecan_model import PyleecanModel


class NoSource(PyleecanModel):
    """Class without source

    Attributes
    ----------
    width : float
        Width of the object
        Unit: m; Default: 1.0
    """

    width: float = 1.0
'''
    namespace = {"__name__": "no_source_module"}
    exec(compile(code, "<no source>", "exec"), namespace)
    cls = namespace["NoSource"]
    with pytest.raises((OSError, TypeError)):
        inspect.getsource(cls)
    assert cls.model_fields["width"].description == "Width of the object"
