"""Writer of the Attributes sections of the class docstrings (tools/docs/write_attributes.py)."""

import sys

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "docs"))

from write_attributes import render, section_span, updated_doc  # noqa: E402

from pyleecan.slot.slot_w11 import SlotW11  # noqa: E402


def test_updated_doc():
    """Section written from the fields, replaced or added; the other sections kept"""
    old = "SlotW11\n\nAttributes\n----------\nW0 : float\n    Old text\n\nNotes\n-----\nKept"
    new = updated_doc(SlotW11, old).splitlines()
    assert new[:5] == ["SlotW11", "", "Attributes", "----------", "W0 : float"]
    assert new[5:7] == ["    Slot isthmus width.", "    Unit: m; Minimum: 0"]
    assert new[-3:] == ["Notes", "-----", "Kept"]
    assert (
        updated_doc(SlotW11, "SlotW11")
        == updated_doc(SlotW11, old).split("\n\nNotes")[0]
    )


def test_render():
    """Docstring source at the indentation of a class body"""
    assert render("One line", "") == '    """One line"""\n'
    assert render("Title\n\nText", "r") == '    r"""Title\n\n    Text\n    """\n'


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
