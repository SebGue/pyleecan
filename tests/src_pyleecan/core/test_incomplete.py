"""None in a field: only in the optional ones, or in an incomplete object."""

import pytest

from pyleecan._core.errors import CheckTypeError
from pyleecan._core.incomplete import (
    incomplete_allowed,
    incomplete_object,
    is_incomplete_allowed,
    is_optional,
    required_fields,
)
from pyleecan._core.io.encoding import encode
from pyleecan._core.io.load import load
from pyleecan.machine import LamSlotWind, MachineSIPMSM
from pyleecan.output import LUTdq
from pyleecan.slot import HoleM50, SlotW10
from pyleecan.use_case import UseCaseLUTdq, UseCaseMTPA


class UseCaseFromLUT(UseCaseMTPA):
    """A field without default typed by a union of classes."""

    lut: LUTdq | UseCaseLUTdq


def test_is_optional():
    assert is_optional(float | None)
    assert not is_optional(float)
    assert not is_optional(list[float | None])


def test_optional_fields():
    hole = HoleM50(magnet_0=None)
    assert hole.magnet_0 is None
    machine = MachineSIPMSM(frame=None, shaft=None)
    assert machine.frame is None and machine.shaft is None
    assert "frame" not in required_fields(MachineSIPMSM)
    assert "W0" in required_fields(SlotW10)


def test_none_rejected():
    slot = SlotW10(W0=1e-3)
    with pytest.raises(CheckTypeError, match="For W0 : float expected, NoneType given"):
        slot.W0 = None
    assert slot.W0 == 1e-3
    with pytest.raises(CheckTypeError):
        SlotW10(W0=None)


def test_minus_one_is_no_default():
    with pytest.raises(CheckTypeError):
        LamSlotWind(slot=-1)


def test_incomplete_object():
    """Fields empty in a block."""
    slot = SlotW10(W0=1e-3)
    with incomplete_allowed():
        slot.W0 = None
        empty = SlotW10(W0=None, H0=2e-3)
    assert slot.W0 is None
    assert empty.W0 is None and empty.H0 == 2e-3
    with pytest.raises(CheckTypeError):  # Out of the block
        slot.H0 = None
    slot.H0 = 3e-3  # The other fields are assigned as usual
    slot.W0 = 2e-3
    assert (slot.W0, slot.H0) == (2e-3, 3e-3)
    assert not is_incomplete_allowed()


def test_incomplete_object_union_and_limits():
    """Fields without default typed by a union of classes, or with limits, left empty."""
    use_case = incomplete_object(UseCaseFromLUT)  # Urms_max > 0, Irms_max > 0
    assert use_case.lut is None and use_case.Urms_max is None and use_case.N0 is None


def test_incomplete_allowed_only_in_the_block():
    with incomplete_allowed():
        assert SlotW10(W0=None).W0 is None
    with pytest.raises(CheckTypeError):
        SlotW10(W0=None)


def test_incomplete_file(tmp_path):
    """The None of a file are kept, in the nested objects too."""
    lam = LamSlotWind(slot=SlotW10(W0=1e-3, Zs=12), L1=0.2)
    with incomplete_allowed():
        lam.slot.W0 = None
        lam.L1 = None
    path = (tmp_path / "lam.json").as_posix()
    lam.save(path)
    loaded = load(path)
    assert loaded.L1 is None and loaded.slot.W0 is None
    assert loaded.slot.Zs == 12
    assert loaded == lam
    assert loaded.model_copy(deep=True) == lam
    assert type(lam).from_object(lam) == lam
    assert load(encode(lam)) == lam
