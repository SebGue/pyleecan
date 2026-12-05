"""Errors of the validation: CheckTypeError, CheckMinError, CheckMaxError."""

from types import UnionType
from typing import Union, get_args, get_origin

from pydantic import BaseModel

from pyleecan._core.errors import (
    CheckMaxError,
    CheckMinError,
    CheckTypeError,
    InitUnKnowClassError,
)
from pyleecan._core.field_values import annotation_classes

_MIN_ERRORS = {"greater_than_equal": ("ge", ">="), "greater_than": ("gt", ">")}
"""{type of a pydantic error: (constraint, operator)} for the minimum values"""
_MAX_ERRORS = {"less_than_equal": ("le", "<="), "less_than": ("lt", "<")}
"""{type of a pydantic error: (constraint, operator)} for the maximum values"""


def check_error(cls, error, constructor=False):
    """Check error of the first error of a pydantic ValidationError.

    ``CheckMinError`` / ``CheckMaxError``
    ("W0 must be >= 0, -1.0 given"), ``CheckTypeError`` ("For W0 : float
    expected, str given"), named after the field (the last name of the error
    location, also for a nested object); ``TypeError`` for an unknown
    constructor argument, ``AttributeError`` for the assignment of an unknown
    attribute .

    Parameters
    ----------
    cls : type
        Model validated
    error : ValidationError
        Error raised by pydantic
    constructor : bool
        True when raised by the constructor (unknown arguments)

    Returns
    -------
    error : Exception
        Error (to raise from the ValidationError)
    """
    details = error.errors(include_url=False)
    if not details:
        return CheckTypeError(str(error))
    # An unknown class first: in a union field (Loss | None) it is not the first error
    unknown = [item for item in details if item["type"] == "unknown_class"]
    detail = unknown[0] if unknown else details[0]
    if unknown:
        names = [part for part in detail["loc"] if isinstance(part, str)]
        return InitUnKnowClassError(
            f"Unknow class name {detail['ctx']['class_name']} when loading"
            + (f" (field {names[0]})" if names else "")
        )
    location = detail["loc"]
    name, info, in_item = _error_field(cls, location)
    if name is None:
        names = [part for part in location if isinstance(part, str)]
        name = names[-1] if names else cls.__name__
    value = detail.get("input")
    context = detail.get("ctx") or {}
    kind = detail["type"]
    if kind == "extra_forbidden":
        if constructor and len(location) == 1:
            return TypeError(
                f"{cls.__name__}.__init__() got an unexpected keyword argument {name!r}"
            )
        return CheckTypeError(f"{name} is not a property of the object")
    if kind == "missing":
        names = [str(item["loc"][-1]) for item in details if item["type"] == "missing"]
        return CheckTypeError(f"You must set {', '.join(names)} ({cls.__name__})")
    if kind == "no_such_attribute":
        return AttributeError(f'{cls.__name__} class has no "{name}" property')
    if kind in ("frozen_instance", "frozen_field"):
        return AttributeError(f"{cls.__name__}.{name} can't be changed (frozen)")
    for errors, error_class in (
        (_MIN_ERRORS, CheckMinError),
        (_MAX_ERRORS, CheckMaxError),
    ):
        if kind in errors:
            key, operator = errors[kind]
            limit = _field_limit(info, key, context.get(key))
            return error_class(f"{name} must be {operator} {limit}, {value} given")
    if info is None:
        return CheckTypeError(f"For {name} : {detail['msg']}")
    if in_item:  # The type of the container given
        annotation = info.annotation
        arguments = [item for item in get_args(annotation) if item is not type(None)]
        if get_origin(annotation) in (Union, UnionType) and len(arguments) == 1:
            annotation = arguments[0]  # Optional container
        origin = get_origin(annotation)
        given = origin.__name__ if isinstance(origin, type) else type(value).__name__
    else:
        given = type(value).__name__
    return CheckTypeError(
        f"For {name} : {_expected_name(info.annotation)} expected, {given} given"
    )


def _error_field(cls, location):
    """Field of an error location: (name, FieldInfo, error on an item of it).

    The location goes through the fields of the nested models; the parts
    after the last field are the indices or keys of a list or a dict field.
    (None, None, False) when the first part is not a field.
    """
    name = info = None
    in_item = False
    model = cls
    for part in location:
        if model is not None and isinstance(part, str) and part in model.model_fields:
            name, info, in_item = part, model.model_fields[part], False
            classes = [
                item
                for item in annotation_classes(info.annotation)
                if isinstance(item, type) and issubclass(item, BaseModel)
            ]
            model = classes[0] if len(classes) == 1 else None
        elif name is None:
            return None, None, False
        else:  # Index or key of a container field (or a model inside it)
            in_item = True
    return name, info, in_item


def _field_limit(info, key, default):
    """Limit of a field as declared (``ge=0``, not the coerced ``0.0``)."""
    for item in getattr(info, "metadata", ()):
        if getattr(item, key, None) is not None:
            return getattr(item, key)
    return default


def _expected_name(annotation):
    """Name of the expected type."""
    if isinstance(annotation, type):
        return annotation.__name__
    return str(annotation).replace("typing.", "")
