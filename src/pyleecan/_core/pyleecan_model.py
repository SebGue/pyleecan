"""Base of the Pyleecan classes, built on pydantic ``BaseModel``.

- Validation: pydantic checks the type of every field, and its bounds (``ge``/``le``
  in ``Field``), at construction AND on assignment (``validate_assignment``).
  Strict mode: no silent conversion ("3" is not an int, True is not an int), but an int
  is accepted for a float; the conversions are in ``field_values``.
- Speed: the usual values are checked without pydantic (``fast_fields``), same result.
- Errors: ``CheckTypeError``, ``CheckMinError``, ``CheckMaxError`` (the pydantic
  ``ValidationError`` chained as ``__cause__``), ``TypeError`` for an unknown argument.
- Optional fields: None only when typed so (``incomplete``).
- Custom setters: a method ``_set_<field>`` runs when the field is assigned, if the field
  is in ``_custom_setters`` (``SlotW11.W3``: W1 and W2 cleared).
- API: ``model_dump(mode="python"|"json")``, ``model_validate(data)``,
  ``model_copy(deep=...)``, ``from_object`` and ``==`` (arrays compared by values).
- Polymorphism: the dump has a ``"__class__"`` key, and a dict with
  ``"__class__"`` builds that class, which must be a subclass of the declared
  type. Unknown keys are rejected, except when loading (``loading``).
- Metadata: the fields are described in the Attributes section of the class docstring,
  read at run time (``docstring_sections``): no source needed. Bounds are
  ``annotated_types.Ge``/``Le`` and the unit ends the description (``Slot isthmus width [m]``,
  ``description_unit``): everything is in ``model_fields``.
"""

from copy import deepcopy
from operator import itemgetter
from typing import Annotated, Any, ClassVar

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    PlainSerializer,
    PlainValidator,
    Strict,
    ValidationError,
    field_validator,
    model_serializer,
    model_validator,
)
from pydantic_core import PydanticCustomError

from pyleecan._core.base import PyleecanBase
from pyleecan._core.class_lookup import LOOKUP, import_class
from pyleecan._core.custom_setters import (
    _DEFERRED_SETTERS,
    call_custom_setter,
    in_custom_setter,
)
from pyleecan._core.docstring_sections import (
    attribute_descriptions,
    source_attribute_docstrings,
)
from pyleecan._core.equality import values_equal
from pyleecan._core.fast_fields import MISS, SCALARS, FastFields, fast_fields
from pyleecan._core.field_values import convert_value, is_scalar
from pyleecan._core.incomplete import (
    incomplete_allowed,
    is_incomplete_allowed,
    pop_empty,
    required_fields,
    set_empty,
)
from pyleecan._core.memory import size_of
from pyleecan._core.loading import (
    is_loading,
    known_values,
    pop_empty_items,
    put_empty_items,
    read_files,
)
from pyleecan._core.validation_errors import check_error


def _to_ndarray(value):
    if isinstance(value, np.ndarray):
        return value
    if isinstance(value, (list, tuple)):
        return np.asarray(value)
    raise PydanticCustomError("ndarray_type", "Input should be a ndarray or a list")


NDArray = Annotated[
    np.ndarray,
    PlainValidator(_to_ndarray, json_schema_input_type=list[Any]),
    PlainSerializer(lambda value: value.tolist(), when_used="json"),
]
"""numpy array: a list is converted; kept in python dumps, a list in JSON dumps"""

Complex = Annotated[complex, Strict(False)]
"""complex number (native pydantic type): int, float and "1+2j" are accepted"""


_FAST: dict[type, FastFields] = {}
"""Checks of each class, found once"""


_EQUALITY: dict[type, tuple[Any, list[str]]] = {}
"""Values of the fields holding a number or a text, names of the others, of each class"""


class PyleecanModel(BaseModel, PyleecanBase):
    """Base of the Pyleecan classes."""

    model_config = ConfigDict(
        strict=True,  # No silent conversion
        validate_assignment=True,  # Check on every assignment, not only at init
        extra="forbid",  # No new attribute
        arbitrary_types_allowed=True,
        revalidate_instances="never",  # Keep the given (sub)class objects
        polymorphic_serialization=True,  # Dump subclass objects with their fields
        # A v1 field name starting with "_" is the alias of the field (without the "_"): both names are accepted, the alias is dumped
        validate_by_name=True,
        validate_by_alias=True,
        serialize_by_alias=True,
    )
    _custom_setters: ClassVar[tuple[str, ...]] = ()
    """Fields set by a method (_set_<field>)"""
    _none_is_default: ClassVar[tuple[str, ...]] = ()
    """Fields whose None, in a file, is the default value"""
    __hash__ = None

    def __deepcopy__(self, memo=None):
        cls = type(self)
        if cls.__private_attributes__:  # User class
            return super().__deepcopy__(memo)
        obj = cls.__new__(cls)  # Already valid values
        values = {
            name: value if type(value) in SCALARS else deepcopy(value, memo)
            for name, value in self.__dict__.items()
        }
        _set_state(obj, values, self.__pydantic_fields_set__.copy())
        return obj

    def __eq__(self, other):
        # BaseModel.__eq__ fails on ndarray fields
        if type(other) is not type(self):
            return False
        values, others = self.__dict__, other.__dict__
        cls = type(self)
        numbers, names = _EQUALITY.get(cls) or _equality(cls)
        if numbers(values) != numbers(others):
            names = values  # NaN, or different
        for name in names:
            if not values_equal(values[name], others[name]):
                return False
        return True

    def __init__(self, /, **data):
        cls = type(self)
        fast = _FAST.get(cls) or _fast(cls)
        if fast.plan is not None:
            values = fast.build(data)
            if values is not None:
                _set_state(self, values, set(data))
                return
        empty = []
        if is_incomplete_allowed():
            data, empty = pop_empty(type(self), data)
        # The values of the custom setters go through them after the
        # validation of the other fields (e.g. setter="simu.input", converted
        # by ParamExplorer._set_setter)
        deferred = {
            name: data.pop(name)
            for name in self._custom_setters
            if name in data and name not in empty
        }
        # A required field is validated too (else it is missing), then set again
        # through its setter
        data.update(
            (name, value)
            for name, value in deferred.items()
            if cls.model_fields[name].is_required()
        )
        token = _DEFERRED_SETTERS.set(frozenset(deferred).union(empty))
        try:
            super().__init__(**data)
            for name, value in deferred.items():
                setattr(self, name, value)  # Through the custom setter
            for name in empty:
                set_empty(self, name)
        except ValidationError as error:
            raise check_error(type(self), error, constructor=True) from error
        finally:
            _DEFERRED_SETTERS.reset(token)

    @classmethod
    def __pydantic_init_subclass__(cls, **kwargs):
        super().__pydantic_init_subclass__(**kwargs)
        LOOKUP.register(cls)  # User classes: loaded by their name
        _set_descriptions(cls)

    def __setattr__(self, name, value):
        cls = type(self)
        check = (_FAST.get(cls) or _fast(cls)).checks.get(name)
        if check is not None:
            checked = check(value)
            if checked is not MISS:
                self.__dict__[name] = checked
                self.__pydantic_fields_set__.add(name)
                return
        if name in self._custom_setters and not in_custom_setter(self, name):
            call_custom_setter(self, name, value)
            return
        if (
            value is None
            and is_incomplete_allowed()
            and name in required_fields(type(self))
        ):
            set_empty(self, name)
            return
        try:
            super().__setattr__(name, value)  # Validated by pydantic
        except ValidationError as error:
            raise check_error(type(self), error) from error

    def __sizeof__(self):
        """Size of the object with its fields."""
        return object.__sizeof__(self) + sum(map(size_of, self.__dict__.values()))

    def copy(self, *args, **kwargs):
        """The copy of pydantic is shallow, the one of v1 was deep."""
        raise AttributeError(
            f"{type(self).__name__}.copy() does not exist: use model_copy(deep=True)"
        )

    @classmethod
    def from_object(cls, other):
        """Object of this class with the fields it shares with another object.

        To change the class of an object (``Lamination.from_object(lam_slot)``); the
        values are copied, the fields of this class only keep their default value.
        """
        names = set(cls.model_fields) & set(type(other).model_fields)
        values = {name: deepcopy(getattr(other, name)) for name in names}
        with incomplete_allowed():  # The other object can be incomplete
            return cls(**values)

    def model_dump_json(self, *, indent=None):  # ty: ignore[invalid-method-override]
        """JSON text of the object, exact (NaN, arrays...: ``io/encoding``)."""
        import orjson

        from pyleecan._core.io.encoding import encode

        option = orjson.OPT_INDENT_2 if indent else 0
        return orjson.dumps(encode(self), option=option).decode()

    def model_post_init(self, context):
        """Run the custom setters on the values which are not given."""
        deferred = _DEFERRED_SETTERS.get()
        for name in self._custom_setters:
            if name not in deferred:  # Called by __init__ with the given value
                call_custom_setter(self, name, getattr(self, name))

    @classmethod
    def model_validate_json(cls, json_data):  # ty: ignore[invalid-method-override]
        """Object of a JSON text written by ``model_dump_json``."""
        from pyleecan._core.io.encoding import decode
        from pyleecan._core.io.loader import Loader

        return cls.model_validate(decode(Loader.parse(json_data)))

    def save(self, save_path="", is_folder=False, type_handle_old=2):
        """Save the object in a .json file.

        Parameters
        ----------
        save_path : str
            Path of the file, or of the folder in folder mode
        is_folder : bool
            True to save the simulation, the machine and the materials in their own files
        type_handle_old : int
            Old files in folder mode: 0 nothing, 1 deleted, 2 moved to "Backup"
        """
        from pyleecan._core.io.saver import save

        save(self, save_path, is_folder=is_folder, type_handle_old=type_handle_old)

    @field_validator("*", mode="before")
    @classmethod
    def _convert_value(cls, value, info):
        return convert_value(cls, info.field_name, value)

    @model_serializer(mode="wrap")
    def _dump_class(self, handler):
        data = handler(self)
        if not isinstance(data, dict):
            # None in a field typed with a class (incomplete object)
            return data
        data["__class__"] = type(self).__name__
        return data

    @model_validator(mode="wrap")
    @classmethod
    def _load_class(cls, data, handler):
        """A dict with "__class__" builds that class (a subclass of cls)."""
        if not (isinstance(data, dict) and "__class__" in data):
            return handler(data)
        target = _import_model(data["__class__"])
        empty, items = (), {}
        if is_loading():
            data = read_files(target, known_values(target, data))
            data, empty = pop_empty(target, data)
            data, items = pop_empty_items(target, data)
        else:
            data = {key: value for key, value in data.items() if key != "__class__"}
        if target is cls:
            obj = handler(data)
        elif issubclass(target, cls):
            obj = target.model_validate(data)
        else:
            raise PydanticCustomError(
                "class_type",
                "{target} is not a subclass of {expected}",
                {"target": target.__name__, "expected": cls.__name__},
            )
        for name in empty:
            set_empty(obj, name)
        put_empty_items(obj, items)
        return obj


def _import_model(class_name):
    """Class of serialized data ("__class__" key), only known at runtime."""
    from pyleecan._core.errors import InitUnKnowClassError

    try:
        return import_class(class_name)
    except InitUnKnowClassError as error:
        raise PydanticCustomError(
            "unknown_class", "Unknown class {class_name}", {"class_name": class_name}
        ) from error


def _fast(cls):
    """Checks of a class without pydantic."""
    fast = _FAST.get(cls)
    if fast is None:
        fast = fast_fields(cls, PyleecanModel)
        if cls.__pydantic_complete__:
            _FAST[cls] = fast
    return fast


def _equality(cls):
    fields = cls.__pydantic_fields__
    numbers = [name for name, info in fields.items() if is_scalar(info.annotation)]
    getter = itemgetter(*numbers) if numbers else lambda values: None
    others = [name for name in fields if name not in numbers]
    _EQUALITY[cls] = getter, others
    return _EQUALITY[cls]


def _set_descriptions(cls):
    """Set the description of each field defined by the class (not the inherited ones).

    The fields of a class are described in the Attributes section of its docstring (``__doc__``),
    which Python keeps in the compiled code: the descriptions are known in an executable too,
    which has no ``.py`` files.

    A class written by a user may describe its fields by docstrings below them instead: Python
    does not keep these, so they are read from the source of the class.
    """
    fields = cls.__pydantic_fields__
    descriptions = attribute_descriptions(vars(cls).get("__doc__"))
    if not descriptions:
        inherited = set()
        for base in cls.__bases__:
            inherited.update(getattr(base, "__pydantic_fields__", ()))
        if set(fields) - inherited:  # New fields: a class of a user
            descriptions = source_attribute_docstrings(cls)
    for name, desc in descriptions.items():
        if desc and name in fields:
            fields[name].description = desc


def _set_state(obj, values, fields_set):
    """Fill a new object with valid values."""
    set_attribute = object.__setattr__
    set_attribute(obj, "__dict__", values)
    set_attribute(obj, "__pydantic_fields_set__", fields_set)
    set_attribute(obj, "__pydantic_extra__", None)
    set_attribute(obj, "__pydantic_private__", None)
