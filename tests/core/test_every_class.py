"""Every class: schema, default object, data."""


import pytest

from pyleecan._core.class_lookup import LOOKUP as PYDANTIC_LOOKUP
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan._core.class_info import ClassInfo

CLASS_NAMES = sorted(ClassInfo().get_dict())


@pytest.mark.parametrize("class_name", CLASS_NAMES)
def test_pydantic_class(class_name):
    """Every pydantic class builds its schema and a default object"""
    cls = PYDANTIC_LOOKUP.import_class(class_name)
    assert issubclass(cls, PyleecanModel)
    assert cls.__module__.startswith("pyleecan.")
    obj = cls()
    assert cls.model_validate(obj.model_dump()) == obj
    assert cls.model_validate_json(obj.model_dump_json()) == obj


def test_pydantic_legacy_field_name():
    """A legacy field starting with "_" keeps its name for methods and files"""
    from pyleecan.elmer.section import Section

    section = Section(section="Body")
    section["a"] = 1  # methods use self._statements
    assert section.statements == section._statements == {"a": 1}
    data = section.model_dump()
    assert data["_statements"] == {"a": 1} and "statements" not in data
    assert Section.model_validate(data) == section
    assert Section(_statements={"b": 2}).statements == {"b": 2}
