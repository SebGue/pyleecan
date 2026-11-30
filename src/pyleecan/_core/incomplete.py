"""Incomplete objects: None in a field which is not optional.

A field accepts None only when it is typed so (``float | None``). Two kinds of objects
can have empty fields all the same, until they are filled:

- an object loaded from a file having None (files of v1, machine saved by the GUI
  before its end): the None is kept, as in v1;
- an object edited by the GUI (``allow_incomplete``), until the GUI edits a working copy
  (Phase 2 Step 6).

The fields are not checked again later: the methods of an incomplete object fail where
they read the empty field.
"""

from contextlib import contextmanager
from types import NoneType, UnionType
from typing import Annotated, Any, Union, get_args, get_origin

_STATE = {"allowed": False}

_REQUIRED: dict[type, frozenset[str]] = {}
"""Fields of each class which are not optional, computed once"""


def is_optional(annotation):
    """True if the annotation accepts None."""
    if annotation in (Any, object, None, NoneType):
        return True
    origin = get_origin(annotation)
    if origin is Annotated:
        return is_optional(get_args(annotation)[0])
    if origin in (Union, UnionType):
        return any(is_optional(option) for option in get_args(annotation))
    return False


def required_fields(cls):
    """Names of the fields of a class which do not accept None."""
    fields = _REQUIRED.get(cls)
    if fields is None:
        fields = frozenset(
            name
            for name, info in cls.model_fields.items()
            if not is_optional(info.annotation)
        )
        _REQUIRED[cls] = fields
    return fields


def allow_incomplete(allowed=True):
    """Accept None in every field when it is assigned (GUI)."""
    _STATE["allowed"] = allowed


def is_incomplete_allowed():
    return _STATE["allowed"]


@contextmanager
def incomplete_allowed():
    """Accept None in every field assigned in the block."""
    before = _STATE["allowed"]
    _STATE["allowed"] = True
    try:
        yield
    finally:
        _STATE["allowed"] = before


def set_empty(obj, name):
    """None in a field, without validation."""
    obj.__dict__[name] = None
    obj.__pydantic_fields_set__.add(name)


def pop_empty(cls, data):
    """Take the None of the fields which are not optional out of loaded data.

    Returns
    -------
    data, names : dict, list
        Data without them (a copy if there are some), names of these fields
    """
    required = required_fields(cls)
    names = [key for key, value in data.items() if value is None and key in required]
    if names:
        data = {key: value for key, value in data.items() if key not in names}
    return data, names
