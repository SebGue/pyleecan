"""Contract of every class: default object, fields, checks, copy, data."""

import annotated_types
import numpy as np
import pytest

from pyleecan._core.class_info import ClassInfo
from pyleecan._core.class_lookup import LOOKUP
from pyleecan._core.errors import CheckMaxError, CheckMinError, CheckTypeError
from pyleecan._core.field_values import _options
from pyleecan._core.incomplete import required_fields
from pyleecan._core.pyleecan_model import PyleecanModel

CLASSES = ClassInfo().get_dict()

WRONG = {
    float: ["1.0", True, [1.0]],
    int: ["1", 1.5, True],
    bool: [1, "True", 0.0],
    str: [1, 1.5, True, ["a"]],
    complex: [True, [1j]],
    np.ndarray: [1.5, "a", True],
}
"""Values refused by the fields of each type"""


@pytest.fixture(params=sorted(CLASSES))
def cls(request):
    return LOOKUP.import_class(request.param)


def new(cls, **kwargs):
    """Object with the default values (a number in the fields without default)"""
    required = [name for name, info in cls.model_fields.items() if info.is_required()]
    return cls(**dict.fromkeys(required, 1.5), **kwargs)


def test_default_object(cls):
    obj = new(cls)
    assert isinstance(obj, PyleecanModel)
    assert cls.__module__.startswith("pyleecan.")
    copy = obj.model_copy(deep=True)
    assert copy == obj and copy is not obj
    assert cls.model_validate(obj.model_dump()) == obj
    assert cls.model_validate_json(obj.model_dump_json()) == obj


def test_class_info(cls):
    info = CLASSES[cls.__name__]
    mothers = [base.__name__ for base in cls.__mro__[1:] if base.__name__ in CLASSES]
    assert info["mother"] == (mothers[0] if mothers else "")
    for method in info["methods"]:
        attribute = getattr(cls, method.split(".")[-1])
        assert not isinstance(attribute, property)
    names = {field.alias or name for name, field in cls.model_fields.items()}
    assert {prop["name"] for prop in info["properties"]} <= names


def test_every_field_is_documented(cls):
    missing = [name for name, info in cls.model_fields.items() if not info.description]
    assert missing == []


def test_types_checked(cls):
    obj = new(cls)
    for name, info in cls.model_fields.items():
        if name in cls._custom_setters:
            continue
        options = _options(info.annotation)
        if len(options) == 1 and options[0] in WRONG:
            before = getattr(obj, name)
            for value in WRONG[options[0]]:
                with pytest.raises(CheckTypeError):
                    setattr(obj, name, value)
            assert getattr(obj, name) is before  # Kept
    for name in required_fields(cls) - set(cls._custom_setters):
        with pytest.raises(CheckTypeError):
            setattr(obj, name, None)


def test_bounds_checked(cls):
    obj = new(cls)
    for name, info in cls.model_fields.items():
        if name in cls._custom_setters:
            continue
        for item in info.metadata:
            if isinstance(item, annotated_types.Ge):
                setattr(obj, name, item.ge)
                with pytest.raises(CheckMinError):
                    setattr(obj, name, item.ge - 1)
            elif isinstance(item, annotated_types.Le):
                setattr(obj, name, item.le)
                with pytest.raises(CheckMaxError):
                    setattr(obj, name, item.le + 1)


def test_unknown_names(cls):
    with pytest.raises(TypeError):
        new(cls, unknown_name=1)
    with pytest.raises(AttributeError):
        new(cls).unknown_name = 1


def test_field_name_of_the_files():
    """A field whose name in the files starts with "_": both names are accepted."""
    from pyleecan.interfaces.elmer.section import Section

    section = Section(section="Body")
    section["a"] = 1  # methods use self._statements
    assert section.statements == section._statements == {"a": 1}
    data = section.model_dump()
    assert data["_statements"] == {"a": 1} and "statements" not in data
    assert Section.model_validate(data) == section
    assert Section(_statements={"b": 2}).statements == {"b": 2}
