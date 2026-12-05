"""Writer of the Attributes sections of the class docstrings (tools/docs/write_attributes.py)."""

import sys

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "docs"))

from write_attributes import render, updated_doc  # noqa: E402

from pyleecan.slot.slot_w11 import SlotW11  # noqa: E402


def test_updated_doc():
    """Section written from the fields, replaced or added; the other sections kept"""
    old = "SlotW11\n\nAttributes\n----------\nW0 : float\n    Old text\n\nNotes\n-----\nKept"
    new = updated_doc(SlotW11, old).splitlines()
    assert new[:6] == [
        "SlotW11",
        "",
        "Attributes",
        "----------",
        "W0 : float, unit m, minimum 0",
        "    Slot isthmus width.",
    ]
    assert new[-3:] == ["Notes", "-----", "Kept"]
    assert (
        updated_doc(SlotW11, "SlotW11")
        == updated_doc(SlotW11, old).split("\n\nNotes")[0]
    )


def test_render():
    """Docstring source at the indentation of a class body"""
    assert render("One line", "") == '    """One line"""\n'
    assert render("Title\n\nText", "r") == '    r"""Title\n\n    Text\n    """\n'
