"""Checks of the fields which do not need pydantic: the usual values, in a few steps.

A value having the type of its field, between its bounds, is what pydantic would give: it is
checked here, ten times faster. Any other value (to convert, wrong, not handled here) is
``MISS``: pydantic checks it, with its errors. Nothing is accepted without a check:
``tests/src_pyleecan/core/test_fast_fields.py`` compares both for each field of each class.

A class with its own validators or configuration only uses pydantic.
"""

from types import NoneType, UnionType
from typing import Annotated, Any, Union, get_args, get_origin

import annotated_types
import numpy as np
from pydantic import Strict
from pydantic.fields import FieldInfo

from pyleecan._core.base import PyleecanBase

MISS: Any = object()
"""Result of a check which lets pydantic decide"""

REQUIRED: Any = object()
"""Default of a field without default value"""

SCALARS = frozenset((bool, int, float, complex, str, NoneType))
"""Immutable types, without objects"""

_EXACT_INT = 2**53
"""Integers of a smaller absolute value are exactly represented by a float"""


# --- checks: value of the field, or MISS
def _bool(value):
    return value if type(value) is bool else MISS


def _str(value):
    return value if type(value) is str else MISS


def _complex(value):
    kind = type(value)
    if kind is complex or kind is np.complex128:
        return value
    if kind is float or kind is np.float64:
        return complex(value)
    if kind is int and -_EXACT_INT < value < _EXACT_INT:
        return complex(value)
    return MISS


def _float(value):
    kind = type(value)
    if kind is float:
        return value
    if kind is np.float64:
        return float(value)
    if kind is int and -_EXACT_INT < value < _EXACT_INT:
        return float(value)
    return MISS


def _int(value):
    return value if type(value) is int else MISS


_TYPES = {bool: _bool, str: _str, complex: _complex, float: _float, int: _int}
"""{type of a field: function which checks and converts a value}"""


# --- classes
class FastFields:
    """Checks of a class.

    Attributes
    ----------
    checks : dict
        {field: check}, without the fields that pydantic always checks
    plan : list or None
        (field, check, default value, default factory) of all the fields, None when
        pydantic builds the objects
    """

    __slots__ = ("checks", "plan")

    def __init__(self, checks, plan):
        self.checks = checks
        self.plan = plan

    def build(self, data):
        """Values and default values of the fields of a new object, None if pydantic builds it."""
        values = {}
        count = 0
        for name, check, default, factory in self.plan:
            if name in data:
                if check is None:
                    return None
                value = check(data[name])
                if value is MISS:
                    return None
                count += 1
            elif factory is not None:
                value = factory()
            elif default is REQUIRED:
                return None
            else:
                value = default
            values[name] = value
        return values if count == len(data) else None  # Alias, unknown name


def _bounded(check, low, high):
    """Check of a number between bounds (None: no bound); NaN is refused by pydantic."""

    def bounded(value):
        value = check(value)
        if value is MISS:
            return MISS
        if (low is None or value >= low) and (high is None or value <= high):
            return value
        return MISS

    return bounded


def _array(value):
    return value if type(value) is np.ndarray else MISS


def _dict(value):
    """Dict of immutable values: copied, as pydantic does."""
    if type(value) is not dict:
        return MISS
    for key, item in value.items():
        if type(key) is not str or type(item) not in SCALARS:
            return MISS
    return value.copy()


def _instance(classes):
    """Object of a Pyleecan class, kept as it is."""

    def instance(value):
        return value if isinstance(value, classes) else MISS

    return instance


def _list_of(classes):
    """List of objects of Pyleecan classes: copied, as pydantic does."""

    def list_of(value):
        if type(value) is not list:
            return MISS
        for item in value:
            if not isinstance(item, classes):
                return MISS
        return value.copy()

    return list_of


def _optional(check):
    def optional(value):
        return None if value is None else check(value)

    return optional


def field_check(info: FieldInfo):
    """Check of a field, None if pydantic checks all its values."""
    from pyleecan._core.pyleecan_model import NDArray

    options, metadata = [], list(info.metadata)
    annotation = info.annotation
    if get_origin(annotation) in (Union, UnionType):
        options.extend(get_args(annotation))
    elif metadata and list(get_args(NDArray)[1:]) == metadata:
        options.append(NDArray)  # pydantic moves its annotations to the field
        metadata = []
    else:
        options.append(annotation)
    is_optional = NoneType in options
    options = [option for option in options if option is not NoneType]
    if len(options) != 1:
        return None
    annotation = options[0]
    if annotation == NDArray:
        check = None if metadata else _array
    else:
        if get_origin(annotation) is Annotated:
            annotation, *others = get_args(annotation)
            metadata += others
        check = _type_check(annotation, metadata)
    if check is None:
        return None
    return _optional(check) if is_optional else check


def _type_check(annotation, metadata):
    """Check of a type without None."""
    low = high = None
    for item in metadata:
        if isinstance(item, annotated_types.Ge):
            low = item.ge
        elif isinstance(item, annotated_types.Le):
            high = item.le
        elif not (isinstance(item, Strict) and annotation is complex):
            return None
    if low is not None or high is not None:
        if annotation not in (int, float):
            return None
        return _bounded(_TYPES[annotation], low, high)
    if annotation in _TYPES:
        return _TYPES[annotation]
    if annotation in (dict, dict[str, Any]):
        return _dict
    if _is_object_class(annotation):
        return _instance(annotation)
    if get_origin(annotation) is list:
        (item,) = get_args(annotation)
        if _is_object_class(item):
            return _list_of(item)
    return None


def _is_object_class(annotation):
    return isinstance(annotation, type) and issubclass(annotation, PyleecanBase)


NOTHING = FastFields({}, None)
"""Class checked by pydantic"""


def fast_fields(cls, base) -> FastFields:
    """Checks of a class, whose base is ``PyleecanModel``."""
    if not cls.__pydantic_complete__ or not _is_plain(cls, base):
        return NOTHING
    fields = cls.__pydantic_fields__
    custom = cls._custom_setters
    checks = {}
    for name, info in fields.items():
        check = None if name in custom or info.alias else field_check(info)
        if check is not None:
            checks[name] = check
    return FastFields(checks, _plan(cls, base, fields, checks))


def _is_plain(cls, base):
    """True without other validators nor configuration than the ones of the base."""
    decorators, expected = cls.__pydantic_decorators__, base.__pydantic_decorators__
    return (
        decorators.field_validators.keys() == expected.field_validators.keys()
        and decorators.model_validators.keys() == expected.model_validators.keys()
        and not decorators.validators
        and not decorators.root_validators
        and cls._convert_value.__func__ is base._convert_value.__func__
        and cls._load_class.__func__ is base._load_class.__func__
        and all(
            cls.model_config.get(name) == value
            for name, value in base.model_config.items()
        )
        and len(cls.model_config) == len(base.model_config)
    )


def _plan(cls, base, fields, checks):
    if (
        cls._custom_setters
        or cls.__init__ is not base.__init__
        or cls.model_post_init is not base.model_post_init
        or cls.__private_attributes__
    ):
        return None
    plan = []
    for name, info in fields.items():
        if info.is_required():
            default, factory = REQUIRED, None
        elif info.default_factory is not None:
            if info.default_factory_takes_validated_data:
                return None
            default, factory = None, info.default_factory
        else:
            default, factory = info.default, None
            if type(default) not in SCALARS:
                return None
        if info.validate_default or info.init is False:
            return None
        plan.append((name, checks.get(name), default, factory))
    return plan
