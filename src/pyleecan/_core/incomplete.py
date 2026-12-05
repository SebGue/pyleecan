"""Incomplete objects: None in a field which is not optional.

A field accepts None only when it is typed so (``float | None``). Two kinds of objects
can have empty fields all the same, until they are filled:

- an object loaded from a file having None (files of v1, machine saved by the GUI
  before its end): the None is kept, as in v1;
- a draft of the GUI (``gui/utils/draft.py``) or an object of a converter, filled step by
  step: ``set_empty``, ``incomplete_object``.

The fields are not checked again later: the methods of an incomplete object fail where
they read the empty field.
"""

from collections.abc import Callable
from contextlib import contextmanager
from contextvars import ContextVar
from types import NoneType, UnionType
from typing import Annotated, Any, Union, get_args, get_origin

import numpy as np

from pyleecan._core.custom_setters import _DEFERRED_SETTERS

_ALLOWED = ContextVar("_ALLOWED", default=False)

_REQUIRED: dict[type, frozenset[str]] = {}
"""Fields of each class which are not optional, computed once"""


_WITHOUT_DEFAULT: dict[type, list[str]] = {}
"""Fields of each class without default value, computed once"""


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


def is_incomplete_allowed():
    """True in an ``incomplete_allowed`` block."""
    return _ALLOWED.get()


@contextmanager
def incomplete_allowed():
    """Accept None in every field in the block (object of an incomplete one, tests)."""
    token = _ALLOWED.set(True)
    try:
        yield
    finally:
        _ALLOWED.reset(token)


def set_empty(obj, name):
    """None in a field, without validation."""
    obj.__dict__[name] = None
    obj.__pydantic_fields_set__.add(name)


def pop_empty(cls, data):
    """Take the None of the fields which are not optional out of loaded data.

    A field without default value which is missing is empty too.

    Returns
    -------
    data, names : dict, list
        Data without them (a copy if there are some), names of these fields
    """
    required = required_fields(cls)
    names = [key for key, value in data.items() if value is None and key in required]
    defaults = [name for name in cls._none_is_default if name in names]
    if defaults:
        names = [name for name in names if name not in defaults]
        data = {key: value for key, value in data.items() if key not in defaults}
    without_default = _without_default(cls)
    names += [name for name in without_default if name not in data]
    if names:
        data = {key: value for key, value in data.items() if key not in names}
        # Replaced by None (set_empty) after the validation
        data.update(
            (name, _placeholder(cls.model_fields[name]))
            for name in names
            if name in without_default
        )
    return data, names


def _no_function(*args, **kwargs):
    """Placeholder of a function field during the validation."""


def _placeholder(info):
    """Value accepted by a field during the validation, replaced by None after it."""
    return _placeholder_of(info.annotation, info.metadata)


def _placeholder_of(annotation, metadata):
    """Value of the type of an annotation, within the limits of the field (metadata)."""
    origin = get_origin(annotation)
    if origin is Annotated:
        return _placeholder_of(get_args(annotation)[0], metadata)
    if origin in (Union, UnionType):
        # The first type of the union (None excluded: the field is not optional)
        option = next(arg for arg in get_args(annotation) if arg is not NoneType)
        return _placeholder_of(option, metadata)
    kind = origin or annotation
    if kind is np.ndarray:
        return np.empty(0)
    if kind in (int, float):
        return kind(_number_within(metadata))
    if kind in (list, dict, tuple, str, bool, complex):
        return kind()
    if isinstance(kind, type) and hasattr(kind, "model_construct"):
        # A class of pyleecan, not validated again, without its custom setters (no values)
        token = _DEFERRED_SETTERS.set(frozenset(kind._custom_setters))
        try:
            return kind.model_construct()
        finally:
            _DEFERRED_SETTERS.reset(token)
    if kind is Callable or str(kind) == "collections.abc.Callable":
        return _no_function
    return 0.0


def _number_within(metadata):
    """A number within the limits of a field (gt, ge, lt, le): 0 if they allow it."""
    value = 0
    for limit in metadata:
        if getattr(limit, "ge", None) is not None:
            value = max(value, limit.ge)
        if getattr(limit, "gt", None) is not None and value <= limit.gt:
            value = limit.gt + 1
    for limit in metadata:
        if getattr(limit, "le", None) is not None:
            value = min(value, limit.le)
        if getattr(limit, "lt", None) is not None and value >= limit.lt:
            value = limit.lt - 1
    return value


def _without_default(cls):
    """Names of the fields which must be given to the constructor (dimensions)."""
    names = _WITHOUT_DEFAULT.get(cls)
    if names is None:
        names = [name for name, info in cls.model_fields.items() if info.is_required()]
        _WITHOUT_DEFAULT[cls] = names
    return names


def incomplete_object(cls, **kwargs):
    """Object of a class, the fields which need a value being empty if it is not given."""
    with incomplete_allowed():
        return cls(**kwargs)
