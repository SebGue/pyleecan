"""Legacy layer of the pydantic Pyleecan classes (Phase 1 only, hand-written).

``LegacyModel`` adds to the target base ``PyleecanModel`` the behaviours of the
legacy classes, so that the generated classes can be validated against them.
Phase 2 removes this layer: the generated classes then derive from
``PyleecanModel`` directly. Its parent links are already removed (Phase 2,
branch release_v2): the methods get their containers as arguments
(``slot.comp_height(lam=lam)``), ``container_or_parent`` returns None
without them.

Legacy behaviours:

- every field accepts None (legacy setters skipped the checks for None),
- ``-1`` sets the default value (e.g. a default object) of a field,
- an int field accepts a float with an integer value (converted to int),
- a function field accepts its source (lambda or path to a python file,
  converted to a ``SourceFunction`` and saved by its source),
- an object field accepts the path of a file to load, or an array for an
  ImportMatrix (``classes_common.legacy_values``),
- the legacy custom property setters (``_set_W3``: W1 and W2 recomputed) are
  called when their field is assigned (``_custom_setters``),
- an existing method can be replaced on an object (e.g. a mock in tests),
- loading ignores the unknown keys (old files, serialization keys),
- a rejected value raises the legacy errors (``CheckTypeError``,
  ``CheckMinError``, ``CheckMaxError``, with the legacy message; the pydantic
  ``ValidationError`` chained as ``__cause__``) and an unknown constructor
  argument a ``TypeError``, on construction, assignment, ``from_dict`` and
  ``model_validate`` (the classes of the target base ``PyleecanModel`` keep
  the pydantic ``ValidationError``),
- legacy API: ``as_dict`` (complex as str, ``type_handle_ndarray``),
  ``from_dict``, ``copy``, ``compare`` and ``_set_None``.
"""

from contextvars import ContextVar
from copy import deepcopy
from inspect import getattr_static
from types import FunctionType, UnionType
from typing import ClassVar, Union, get_args, get_origin

import numpy as np
from pydantic import BaseModel, ValidationError, field_validator

from pyleecan.classes_common.custom_setters import call_custom_setter, in_custom_setter
from pyleecan.classes_common.equality import compare_values
from pyleecan.classes_common.errors import CheckMaxError, CheckMinError, CheckTypeError
from pyleecan.classes_common.functions import SourceFunction, is_function_annotation
from pyleecan.classes_common.legacy_dump import is_complex_annotation, legacy_field
from pyleecan.classes_common.legacy_values import (
    annotation_classes,
    holds_pyleecan_objects,
    legacy_object_value,
    load_folder,
    load_serialized_items,
)
from pyleecan.Classes_pydantic._pyleecan_model import PyleecanModel


_DEFERRED_SETTERS = ContextVar("_DEFERRED_SETTERS", default=frozenset())
"""Custom-setter fields of the object being built, set after its validation"""


_NUMBERS = (int, float, complex, np.number)
"""Values of the fast path of LegacyModel._legacy_values"""

_FIELD_RULES: dict[tuple[type, str], tuple[bool, bool]] = {}
"""(complex field, int field) of each (class, field), computed once"""


def _field_rules(cls, name, field_info):
    """Whether a field is typed complex, and int (cached per class)."""
    key = (cls, name)
    rules = _FIELD_RULES.get(key)
    if rules is None:
        rules = (
            is_complex_annotation(field_info.annotation),
            field_info.annotation in (int, int | None),
        )
        _FIELD_RULES[key] = rules
    return rules


class LegacyModel(PyleecanModel):
    """Legacy layer of the Pyleecan classes built on pydantic."""

    _custom_setters: ClassVar[tuple[str, ...]] = ()
    """Fields set by a legacy custom setter (_set_<field>, generated)"""

    def __init__(self, /, *, init_dict=None, init_str=None, **data):
        """Legacy constructor arguments: init_str (file to load) and init_dict.

        The values of init_dict override the keyword arguments; the class built
        is the class called ("__class__" and the unknown keys are ignored).
        """
        if init_str is not None:  # Load from a file
            from pyleecan.Functions_pydantic.load import load_init_dict

            init_dict = load_init_dict(init_str)[1]
        if init_dict is not None:
            if not isinstance(init_dict, dict):
                raise TypeError(
                    f"init_dict must be a dict, not {type(init_dict).__name__}"
                )
            data.update(type(self)._loaded_values(init_dict))
        # The values of the custom setters go through them after the
        # validation of the other fields (e.g. setter="simu.input", converted
        # by ParamExplorer._set_setter), as the legacy constructor
        deferred = {
            name: data.pop(name) for name in self._custom_setters if name in data
        }
        token = _DEFERRED_SETTERS.set(frozenset(deferred))
        try:
            super().__init__(**data)
            for name, value in deferred.items():
                setattr(self, name, value)  # Through the custom setter
        except ValidationError as error:
            raise legacy_check_error(type(self), error, constructor=True) from error
        finally:
            _DEFERRED_SETTERS.reset(token)

    def model_post_init(self, context):
        deferred = _DEFERRED_SETTERS.get()
        for name in self._custom_setters:  # Called by the legacy constructor
            if name not in deferred:  # Called by __init__ with the given value
                call_custom_setter(self, name, getattr(self, name))

    def __setattr__(self, name, value):
        if name in self._custom_setters and not in_custom_setter(self, name):
            call_custom_setter(self, name, value)
            return
        if name not in type(self).model_fields and not name.startswith("_"):
            attribute = getattr_static(type(self), name, None)
            if isinstance(attribute, (FunctionType, staticmethod, classmethod)):
                # Like FrozenClass, an existing method can be replaced on an
                # object (e.g. by a mock in tests); it is not a field: not
                # dumped or copied
                object.__setattr__(self, name, value)
                return
        try:
            super().__setattr__(name, value)  # Validated by pydantic
        except ValidationError as error:
            raise legacy_check_error(type(self), error) from error

    @field_validator("*", mode="wrap")
    @classmethod
    def _legacy_values(cls, value, handler, info):
        """Legacy values: None, -1, integral float for int, function source."""
        if value is None:
            return None
        field_info = cls.model_fields[info.field_name]
        # Fast paths (Phase 2, bulk creation of the geometry objects): a number
        # or an object needs none of the conversions of the other values
        if isinstance(value, PyleecanModel):
            return handler(value)
        if isinstance(value, _NUMBERS):
            is_complex, is_int = _field_rules(cls, info.field_name, field_info)
            if is_complex and isinstance(value, (int, float)) and not isinstance(value, bool):
                return value  # Legacy: an int or a float given to a complex is kept
            if type(value) is int and value == -1:
                if field_info.default_factory is not None:
                    return field_info.default_factory()
                classes = annotation_classes(field_info.annotation)
                if classes:  # Like the legacy setters: the declared class
                    return classes[0]()
            if is_int and isinstance(value, (float, np.floating)) and value % 1 == 0:
                value = int(value)
            return handler(value)
        if (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and is_complex_annotation(field_info.annotation)
        ):
            return value  # Legacy: an int or a float given to a complex is kept
        if type(value) is int and value == -1:
            if field_info.default_factory is not None:
                return field_info.default_factory()
            classes = annotation_classes(field_info.annotation)
            if classes:  # Like the legacy setters: the declared class
                return classes[0]()
        if (
            isinstance(value, (float, np.floating))
            and value % 1 == 0
            and field_info.annotation in (int, int | None)
        ):
            value = int(value)
        elif isinstance(value, str) and is_function_annotation(field_info.annotation):
            try:
                value = SourceFunction(value)
            except ValueError:
                pass  # Rejected by the pydantic validation
        elif (
            isinstance(value, list)
            and any(item is None for item in value)
            and holds_pyleecan_objects(field_info.annotation)
        ):
            # Legacy: a list of objects accepts None items (e.g.
            # XOutput.output_list = [None] * nb_simu, filled by VarSimu.run);
            # the other items are validated one by one
            return [
                None if item is None else handler([item])[0] for item in value
            ]
        elif isinstance(value, (list, tuple, dict)) and not holds_pyleecan_objects(
            field_info.annotation
        ):
            from pyleecan.Classes_pydantic._import import import_class

            # Dumps of objects in a list of plain values: the objects (as
            # the dataclass layer)
            value = load_serialized_items(value, import_class)
        else:
            from pyleecan.Classes_pydantic._import import import_class

            value = legacy_object_value(value, field_info.annotation, import_class)
            if value is None:
                return None  # Missing file (folder mode)
            if isinstance(value, list) and any(item is None for item in value):
                # A file of the list is missing (folder mode)
                return [
                    None if item is None else handler([item])[0] for item in value
                ]
        return handler(value)

    @classmethod
    def _loaded_values(cls, data):
        """Like the legacy init_dict, the keys that are not fields are ignored.

        These are the serialization keys ("__class__", "__save_date__",
        "__version__") and the properties removed since the file was saved. The
        constructor and the assignments still reject unknown fields.
        """
        keys = set(cls.model_fields)
        keys.update(  # Legacy names of the renamed fields (e.g. "_statements")
            info.alias for info in cls.model_fields.values() if info.alias
        )
        return {key: value for key, value in data.items() if key in keys}

    # Legacy API
    @classmethod
    def from_dict(cls, data, *, base_path=None):
        """Build an object from its as_dict serialization.

        base_path: folder of the objects saved in separate files (folder mode).
        """
        try:
            with load_folder(base_path):
                return cls.model_validate(data)
        except ValidationError as error:
            raise legacy_check_error(cls, error) from error

    def as_dict(self, type_handle_ndarray=0, keep_function=False, **kwargs):
        """Serialize the object in the legacy dictionary format.

        type_handle_ndarray: 0 ndarray as list, 1 copy of the ndarray, 2 ndarray.
        Complex values are str, as the legacy setters stored them.
        """
        if type_handle_ndarray not in (0, 1, 2):
            raise ValueError(f"Unknown type_handle_ndarray: {type_handle_ndarray}")
        values = {}
        for name, info in type(self).model_fields.items():
            extra = (
                info.json_schema_extra
                if isinstance(info.json_schema_extra, dict)
                else {}
            )
            values[info.alias or name] = legacy_field(  # Legacy name of a renamed field
                getattr(self, name),
                is_complex_annotation(info.annotation),
                extra.get("as_dict"),
                type_handle_ndarray,
                keep_function,
                kwargs,
            )
        values["__class__"] = type(self).__name__
        return values

    def copy(self):
        """Deep copy of the object."""
        return deepcopy(self)

    def __deepcopy__(self, memo=None):
        values = {
            name: deepcopy(getattr(self, name), memo)
            for name in type(self).model_fields
        }
        return type(self).model_construct(**values)  # Already valid values

    def compare(self, other, name="self", ignore_list=None, is_add_value=False):
        """Return the paths of the differing values."""
        if type(other) is not type(self):
            return [f"type({name})"]
        differences = []
        for field_name in type(self).model_fields:
            left = getattr(self, field_name)
            right = getattr(other, field_name)
            path = f"{name}.{field_name}"
            differences.extend(
                compare_values(left, right, path, ignore_list, is_add_value)
            )
        ignored = set(ignore_list or ())
        return [item for item in differences if item not in ignored]

    def _set_None(self):
        """Set the fields to None, recursively clearing the nested objects."""
        for name in type(self).model_fields:
            value = getattr(self, name)
            if isinstance(value, LegacyModel):
                value._set_None()
            else:
                setattr(self, name, None)


_MIN_ERRORS = {"greater_than_equal": ("ge", ">="), "greater_than": ("gt", ">")}
_MAX_ERRORS = {"less_than_equal": ("le", "<="), "less_than": ("lt", "<")}


def legacy_check_error(cls, error, constructor=False):
    """Legacy error of the first error of a pydantic ValidationError.

    Same errors and messages as the legacy classes: ``CheckMinError`` / ``CheckMaxError``
    ("W0 must be >= 0, -1.0 given"), ``CheckTypeError`` ("For W0 : float
    expected, str given"), named after the field (the last name of the error
    location, also for a nested object); ``TypeError`` for an unknown
    constructor argument, ``AttributeError`` for the assignment of an unknown
    attribute (message of the legacy ``FrozenError``).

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
        Legacy error (to raise from the ValidationError)
    """
    details = error.errors(include_url=False)
    if not details:
        return CheckTypeError(str(error))
    detail = details[0]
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
    if kind == "no_such_attribute":  # Legacy FrozenError message
        return AttributeError(f'{cls.__name__} class has no "{name}" property')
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
    if in_item:  # Like the dataclass checks: the type of the container given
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
    """Name of the expected type, as in the dataclass messages."""
    if isinstance(annotation, type):
        return annotation.__name__
    return str(annotation).replace("typing.", "")
