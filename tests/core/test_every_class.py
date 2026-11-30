"""Every class: schema, default object, legacy dictionary."""


import pytest

from pyleecan.Classes_pydantic._import import LOOKUP as PYDANTIC_LOOKUP
from pyleecan.Classes_pydantic._pyleecan_model import PyleecanModel
from pyleecan.Classes_pydantic._class_info import ClassInfo

CLASS_NAMES = sorted(ClassInfo().get_dict())


@pytest.mark.parametrize("class_name", CLASS_NAMES)
def test_pydantic_class(class_name):
    """Every pydantic class builds its schema and a default object"""
    cls = PYDANTIC_LOOKUP.import_class(class_name)
    assert issubclass(cls, PyleecanModel)
    assert cls.__module__.startswith("pyleecan.Classes_pydantic.")
    obj = cls()
    assert type(obj).from_dict(obj.as_dict()) == obj


def test_pydantic_legacy_field_name():
    """A legacy field starting with "_" keeps its name for methods and files"""
    from pyleecan.Classes_pydantic.elmer.section import Section

    section = Section(section="Body")
    section["a"] = 1  # methods use self._statements
    assert section.statements == section._statements == {"a": 1}
    data = section.as_dict()
    assert data["_statements"] == {"a": 1} and "statements" not in data
    assert Section.from_dict(data) == section
    assert Section(_statements={"b": 2}).statements == {"b": 2}
