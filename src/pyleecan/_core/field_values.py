"""Conversion of the values given to the fields.

- a number to the type of the field: an integral float for an int, a real number for a
  complex,
- a function given by its source (lambda or path of a python file) to a ``SourceFunction``,
- an array or a list given for an ``ImportMatrix`` to an ``ImportMatrixVal``,
- the dumps of objects held by a list or a dict of plain values to objects.

The conversion of a dict into an object is done by the validation.
"""

from collections.abc import Callable
from types import NoneType, UnionType
from typing import Annotated, Any, Literal, Union, get_args, get_origin

import numpy as np
from pydantic_core import PydanticCustomError

from pyleecan._core.base import PyleecanBase
from pyleecan._core.class_lookup import import_class
from pyleecan._core.functions import SourceFunction, is_function_annotation

_CONVERSIONS: dict[tuple[type, str], Callable[[Any], Any] | None] = {}
"""Conversion (or None) of each (class, field), found once"""


def annotation_classes(annotation):
    """Pyleecan classes accepted by an annotation (X, X | None)."""
    if get_origin(annotation) in (Union, UnionType):
        return tuple(
            cls
            for option in get_args(annotation)
            if option is not NoneType
            for cls in annotation_classes(option)
        )
    if isinstance(annotation, type) and issubclass(annotation, PyleecanBase):
        return (annotation,)
    return ()


def holds_pyleecan_objects(annotation):
    """True if a field of this annotation holds Pyleecan objects.

    A Pyleecan class, or a list, tuple, dict or union containing one.
    """
    from typing import ForwardRef

    if get_origin(annotation) is Literal:
        return False  # Its arguments are values, not annotations
    if isinstance(annotation, (str, ForwardRef)):
        return True  # Not resolved
    if isinstance(annotation, type):
        return issubclass(annotation, PyleecanBase)
    return any(holds_pyleecan_objects(argument) for argument in get_args(annotation))


def is_complex_annotation(annotation):
    """True for complex, complex | None or an Annotated complex."""
    return _options(annotation) == [complex]


def is_scalar(annotation):
    """True for a bool, a number or a text (or None)."""
    return all(
        option in (bool, int, float, complex, str) for option in _options(annotation)
    )


def _options(annotation):
    """Types accepted by an annotation, without None."""
    origin = get_origin(annotation)
    if origin is Annotated:
        return _options(get_args(annotation)[0])
    if origin in (Union, UnionType):
        return [
            option
            for item in get_args(annotation)
            if item is not NoneType
            for option in _options(item)
        ]
    return [annotation]


def convert_value(cls, name, value):
    """Value to validate for a field of a class."""
    key = (cls, name)
    try:
        conversion = _CONVERSIONS[key]
    except KeyError:
        conversion = _CONVERSIONS[key] = _conversion(cls.model_fields[name].annotation)
    return value if conversion is None or value is None else conversion(value)


def _conversion(annotation):
    """Function converting the values of a field, None if there is none."""
    options = _options(annotation)
    if options == [int]:
        return _integral
    if options == [complex]:
        return _complex
    if is_function_annotation(annotation):
        return _function
    if any(cls.__name__ == "ImportMatrix" for cls in annotation_classes(annotation)):
        return _import_matrix
    if not holds_pyleecan_objects(annotation) and any(
        option is Any or (get_origin(option) or option) in (list, tuple, dict)
        for option in options
    ):
        return _serialized_items
    return None


def _integral(value):
    if isinstance(value, (float, np.floating)) and value % 1 == 0:
        return int(value)
    return value


def _complex(value):
    if isinstance(value, bool):
        raise PydanticCustomError("complex_type", "Input should be a complex")
    if isinstance(value, (int, float)):
        return complex(value)
    return value


def _function(value):
    if isinstance(value, str):
        try:
            return SourceFunction(value)
        except ValueError:
            pass  # Rejected by the validation
    return value


def _import_matrix(value):
    if isinstance(value, (np.ndarray, list)):
        return import_class("ImportMatrixVal")(value=np.asarray(value))
    return value


def _serialized_items(value):
    if isinstance(value, dict):
        if "__class__" in value:
            return import_class(value["__class__"]).model_validate(value)
        return {key: _serialized_items(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_serialized_items(item) for item in value]
    if isinstance(value, tuple):
        return tuple(_serialized_items(item) for item in value)
    return value
