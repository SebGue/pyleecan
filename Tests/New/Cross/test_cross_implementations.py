"""Integrity: pydantic classes compared with the legacy ones (until the switch)."""

import importlib
import json

import pytest

from pyleecan.classes_common.class_lookup import NORMALIZATION_CLASS_NAMES
from pyleecan.classes_common.equality import values_equal
from pyleecan.Classes_pydantic._import import import_class
from pyleecan.definitions import DOC_DIR
from pyleecan.Generator.read_fct import read_all

CLASS_NAMES = sorted(read_all(DOC_DIR))
LEGACY_NAMES = {new: legacy for legacy, new in NORMALIZATION_CLASS_NAMES.items()}
"""New name -> legacy name of the renamed classes (accepted difference)"""


def _legacy_class(name):
    return getattr(importlib.import_module(f"pyleecan.Classes.{name}"), name)


def _with_legacy_names(data):
    """as_dict with the legacy names of the renamed classes."""
    if isinstance(data, dict):
        return {
            key: LEGACY_NAMES.get(value, value)
            if key == "__class__"
            else _with_legacy_names(value)
            for key, value in data.items()
        }
    if isinstance(data, list):
        return [_with_legacy_names(item) for item in data]
    return data


@pytest.mark.parametrize("class_name", CLASS_NAMES)
def test_default_as_dict_like_legacy(class_name):
    """The default object has the same legacy dictionary as the legacy class"""
    legacy = _legacy_class(class_name)().as_dict()
    new = import_class(class_name)().as_dict()
    assert values_equal(_with_legacy_names(new), legacy)


@pytest.mark.parametrize("class_name", CLASS_NAMES)
def test_load_legacy_dict(class_name):
    """The legacy dictionary (through JSON) loads as the default object"""
    cls = import_class(class_name)
    data = json.loads(json.dumps(_legacy_class(class_name)().as_dict()))
    assert cls.from_dict(data) == cls()


def test_target_dump_with_none_object_field():
    """A class-typed field set to None (legacy layer) dumps as None (Step 18:
    the pydantic dump of a loaded Toyota_Prius failed on Material.mag)."""
    material = import_class("Material")()
    material.mag = None
    data = material.model_dump()
    assert data["mag"] is None and data["__class__"] == "Material"
