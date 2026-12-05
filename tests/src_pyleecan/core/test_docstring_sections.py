"""Field descriptions read from the Attributes section of the class docstrings (no source needed)."""

import inspect

import pytest

from pyleecan._core.docstring_sections import (
    attribute_descriptions,
    description_unit,
    section_span,
)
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
    """Description line of each field; not the line of the unit, default and limits."""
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
    """Own and inherited fields."""
    assert SlotW11.model_fields["W0"].description == "Slot isthmus width [m]"
    assert SlotW11.model_fields["Zs"].description == "Slot number"  # Field of Slot


@pytest.mark.parametrize(
    "description, unit",
    [
        ("Slot isthmus width [m]", "m"),
        ("height or angle (See Schematics) [m or rad]", "m or rad"),
        ("Losses [W/(m3*T2*Hz2)]", "W/(m3*T2*Hz2)"),
        ("[m]", "m"),
        ("slot number", ""),
        ("list of [Line] objects", ""),  # Brackets not at the end
        ("Ratio[%]", ""),  # Not a separate word
        (None, ""),
    ],
)
def test_description_unit(description, unit):
    """Unit at the end of the description, in brackets."""
    assert description_unit(description) == unit


def test_units_of_the_fields():
    """The unit read by the GUI and ClassInfo is the one of the description."""
    from pyleecan._core.class_info import ClassInfo

    prop = ClassInfo().get_dict()["SlotW11"]["prop_dict"]
    assert (prop["W0"]["unit"], prop["H1"]["unit"], prop["Zs"]["unit"]) == (
        "m",
        "m or rad",
        "",
    )


def test_descriptions_without_source():
    """A class whose module source cannot be read (executable): descriptions from __doc__."""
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
