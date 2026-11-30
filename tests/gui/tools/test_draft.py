"""Draft of an object edited by a page (without Qt)."""

import pytest

from pyleecan._core.errors import CheckTypeError
from pyleecan._core.incomplete import allow_incomplete, is_incomplete_allowed, set_empty
from pyleecan.gui.tools.draft import Draft, missing_message
from pyleecan.material.material import Material
from pyleecan.slot.slot_w10 import SlotW10

FIELDS = ("W0", "W1")


@pytest.fixture(autouse=True)
def no_global_switch():
    """The draft does not need the empty fields to be accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    yield
    allow_incomplete(before)


def test_copy():
    slot = SlotW10(W0=0.01, wedge_mat=Material(name="wedge"))
    draft = Draft(slot, FIELDS)
    draft.set("W0", 0.02)
    assert slot.W0 == 0.01
    assert draft.obj.wedge_mat is slot.wedge_mat
    result = draft.result()
    draft.set("W0", 0.03)
    assert result.W0 == 0.02


def test_empty():
    draft = Draft(SlotW10(), FIELDS)
    assert draft.missing == [] and not draft.is_edited
    draft.set("W0", None)
    assert draft.missing == ["W0"] and draft.is_edited
    draft.set("W1", None)
    assert draft.missing == ["W0", "W1"]
    assert missing_message(draft.missing) == "You must set W0, W1 !"
    draft.set("wedge_mat", None)  # Optional
    draft.set("W0", 1)
    draft.set("W1", 2)
    assert draft.missing == [] and draft.error_message is None


def test_refused():
    draft = Draft(SlotW10(), FIELDS)
    draft.set("W0", -1.0)
    draft.set("W1", "a")
    assert draft.obj.W0 is None and draft.obj.W1 is None
    assert draft.missing == []
    assert draft.errors == {
        "W0": "W0 must be >= 0",
        "W1": "For W1 : float expected, str given",
    }
    assert draft.error_message == "W0 must be >= 0\nFor W1 : float expected, str given"
    draft.set("W0", 1.0)
    draft.set("W1", None)
    assert draft.missing == ["W1"] and draft.error_message is None


def test_unfinished_object():
    """Fields the page does not show: default value"""
    slot = SlotW10()
    for name in ("W0", "W2", "is_bore", "Zs"):
        set_empty(slot, name)
    draft = Draft(slot, ("W0", "Zs"))
    assert draft.missing == ["W0", "Zs"]
    assert draft.obj.is_bore is True
    assert draft.obj.W2 == SlotW10().W2


def test_only_the_draft():
    with pytest.raises(CheckTypeError):
        SlotW10().W0 = None
