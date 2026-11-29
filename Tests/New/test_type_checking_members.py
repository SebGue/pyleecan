"""Step 14: members of the daughters declared on the base classes for the
type checkers only (TYPE_CHECKING_MEMBERS): no field, no attribute at runtime."""

import pytest

from pyleecan.Classes_pydantic._import import import_class
from pyleecan.Generator.ClassGenerator.New.class_generator import TYPE_CHECKING_MEMBERS


def _members(spec):
    for line in spec["lines"]:
        name = line[4:].split("(")[0] if line.startswith("def ") else line.split(":")[0]
        yield name.strip()


@pytest.mark.parametrize("class_name", sorted(TYPE_CHECKING_MEMBERS))
def test_declared_members_absent_at_runtime(class_name):
    cls = import_class(class_name)
    for name in _members(TYPE_CHECKING_MEMBERS[class_name]):
        assert name not in cls.model_fields
        assert name not in vars(cls)


def test_daughter_keeps_its_own_member():
    MachineIPMSM = import_class("MachineIPMSM")
    machine = MachineIPMSM()
    assert machine.stator is not None and machine.rotor is not None
