"""The checks without pydantic (``_core/fast_fields.py``) give the result of pydantic."""

import numpy as np
import pytest
from pydantic import BaseModel, Field, field_validator

from pyleecan._core import pyleecan_model
from pyleecan._core.class_info import ClassInfo
from pyleecan._core.class_lookup import LOOKUP
from pyleecan._core.fast_fields import MISS, NOTHING, fast_fields
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.geometry import Arc1, Segment
from pyleecan.machine import Lamination, LamSlotWind, Shaft
from pyleecan.material import Material
from pyleecan.slot import SlotM10, SlotW10

CLASSES = sorted(ClassInfo().get_dict())


class MyFloat(float):
    """Not a float for the fast checks."""


VALUES = [
    None,
    True,
    False,
    0,
    1,
    -1,
    3,
    2**60,
    -(2**70),
    0.0,
    0.25,
    1.0,
    -2.5,
    1e300,
    float("inf"),
    float("nan"),
    MyFloat(0.5),
    np.float64(0.25),
    np.float64("nan"),
    np.float32(0.5),
    np.int64(2),
    np.bool_(True),
    1 + 2j,
    np.complex128(1 + 2j),
    np.complex64(1j),
    "",
    "a",
    "1",
    np.str_("a"),
    b"a",
    [],
    [1, 2.0],
    ["a"],
    (),
    (1, 2),
    {},
    {"a": 1, "b": None},
    {1: "a"},
    {"a": [1]},
    {"a": {"b": 1}},
    np.zeros(3),
    np.array([1j]),
    np.array(["a"]),
    Segment(begin=0j, end=1j),
    Arc1(),
    SlotW10(Zs=6),
    SlotM10(Zs=6),
    Lamination(),
    LamSlotWind(),
    Material(),
    [Segment(begin=0j, end=1j)],
    [SlotW10(Zs=6)],
    [Segment(begin=0j, end=1j), 1],
    [Segment(begin=0j, end=1j), None],
    [None],
]


def same(left, right):
    """Same type and value (NaN included), same items of the containers."""
    if type(left) is not type(right):
        return False
    if isinstance(left, list):
        return len(left) == len(right) and all(map(same, left, right))
    if isinstance(left, dict):
        return list(left) == list(right) and all(same(left[k], right[k]) for k in left)
    if isinstance(left, (np.ndarray, PyleecanModel)):
        return left is right
    return left == right or (left != left and right != right)


def pydantic_value(cls, values, name, value):
    """Value given by pydantic alone to a field of an object."""
    obj = cls.model_construct(**values)
    BaseModel.__setattr__(obj, name, value)
    return obj.__dict__[name]


def new(cls, **values):
    """Object with the default values (a number in the fields without default)"""
    required = [name for name, info in cls.model_fields.items() if info.is_required()]
    return cls(**{**dict.fromkeys(required, 1.5), **values})


@pytest.fixture(params=CLASSES)
def cls(request):
    return LOOKUP.import_class(request.param)


def test_checks(cls):
    """Each field, with every kind of value"""
    values = dict(new(cls).__dict__)
    for name, check in fast_fields(cls, PyleecanModel).checks.items():
        for value in VALUES:
            checked = check(value)
            if checked is MISS:
                continue
            expected = pydantic_value(cls, values, name, value)
            assert same(checked, expected), (name, value)
            if isinstance(value, (list, dict)):
                assert checked is not value and expected is not value


def test_new_object(cls, monkeypatch):
    """Objects built with and without pydantic"""
    fast = fast_fields(cls, PyleecanModel)
    given = [{}]
    given += [
        {name: value}
        for name, check in fast.checks.items()
        for value in (0.5, 1, 1j, "a", True, None, {"a": 1})
        if check(value) is not MISS
    ]
    monkeypatch.setitem(pyleecan_model._FAST, cls, fast)
    quick = [new(cls, **values) for values in given]
    monkeypatch.setitem(pyleecan_model._FAST, cls, NOTHING)
    for obj, values in zip(quick, given):
        expected = new(cls, **values)
        assert list(obj.__dict__) == list(expected.__dict__)
        assert obj.__pydantic_fields_set__ == expected.__pydantic_fields_set__
        assert obj.__pydantic_extra__ == expected.__pydantic_extra__
        assert obj.__pydantic_private__ == expected.__pydantic_private__
        for name, value in obj.__dict__.items():
            other = expected.__dict__[name]
            assert type(value) is type(other), name
            assert str(value) == str(other) or "object at" in str(value), name


def test_covered():
    """Most of the fields do not need pydantic"""
    names = ("Segment", "SurfLine", "SlotW10", "LamSlotWind", "Magnet")
    for name in names:
        cls = LOOKUP.import_class(name)
        fast = fast_fields(cls, PyleecanModel)
        assert fast.plan is not None, name
        assert len(fast.checks) >= 0.7 * len(cls.model_fields), name


def test_defaults_not_shared():
    first, second = LamSlotWind(), LamSlotWind()
    assert first.mat_type is not second.mat_type
    assert first.notch is not second.notch


def test_equal_nan():
    """As the NaN of the arrays: an object equals its copy"""
    nan = float("nan")
    first, second = Segment(begin=complex(nan, 1)), Segment(begin=complex(nan, 1))
    assert first == second == first.model_copy(deep=True)
    assert first != Segment(begin=1j)
    first.prop_dict, second.prop_dict = {"a": nan}, {"a": float("nan")}
    assert first == second
    second.prop_dict = {"a": 1.0}
    assert first != second


def test_copy_is_deep():
    shaft = Shaft()
    copy = shaft.model_copy(deep=True)
    assert copy.mat_type is not shaft.mat_type
    assert copy == shaft
    copy.mat_type.name = "other"
    assert copy != shaft


def test_user_class():
    """A class with its own validators or configuration only uses pydantic."""

    class WithValidator(PyleecanModel):
        size: float = Field(default=1.0, ge=0)

        @field_validator("size")
        @classmethod
        def check_size(cls, value):
            return 2 * value

    class WithConfig(PyleecanModel, frozen=True):
        size: float = 1.0

    class WithInit(PyleecanModel):
        size: float = 1.0

        def __init__(self, /, **data):
            super().__init__(**{"size": 3.0, **data})

    assert fast_fields(WithValidator, PyleecanModel) is NOTHING
    assert WithValidator(size=2.0).size == 4.0
    assert fast_fields(WithConfig, PyleecanModel) is NOTHING
    with pytest.raises(Exception):
        WithConfig().size = 2.0
    assert WithInit().size == 3.0
    assert WithInit(size=1.0).size == 1.0
