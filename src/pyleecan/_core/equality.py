"""Equality of Pyleecan values, shared by the class implementations."""

import numpy as np

from pyleecan._core.base import PyleecanBase


def values_equal(left, right):
    """True if two field values are equal (numpy arrays compared by values).

    Lists, tuples and dicts are compared item by item, so that the numpy arrays
    they hold do not raise; Pyleecan objects use their own ``__eq__``; NaN
    values are equal (an object equals its copy).

    Parameters
    ----------
    left, right : object
        Values to compare

    Returns
    -------
    is_equal : bool
        True if the values are equal
    """
    if left is None or right is None:
        return left is right
    if isinstance(left, PyleecanBase):
        return left == right
    if isinstance(left, np.ndarray) or isinstance(right, np.ndarray):
        if _same_bytes(left, right):
            return True
        try:
            return bool(np.array_equal(left, right, equal_nan=True))
        except TypeError:  # equal_nan on non numeric arrays
            return bool(np.array_equal(left, right))
    if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)):
        return len(left) == len(right) and all(
            values_equal(a, b) for a, b in zip(left, right, strict=True)
        )
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(
            values_equal(left[key], right[key]) for key in left
        )
    try:
        return bool(left == right) or bool(left != left and right != right)
    except (TypeError, ValueError):
        return False


def _same_bytes(left, right):
    """True for small arrays of numbers with the same bytes (faster than array_equal)."""
    return (
        type(left) is type(right)
        and left.dtype == right.dtype
        and left.shape == right.shape
        and left.size < 1000
        and not left.dtype.hasobject
        and left.tobytes() == right.tobytes()
    )


def differences(left, right, name="self", ignore=(), is_add_value=False):
    """Paths of the differences between two values, to explain an inequality.

    Pyleecan objects are compared field by field, lists and dicts of objects item by
    item (``"self.line_list[0].end"``, ``"len(self.line_list)"`` for a length
    difference), the other values as a whole.

    Parameters
    ----------
    left, right : object
        Values to compare
    name : str
        Name of the values in the paths
    ignore : list
        Paths of the differences to ignore
    is_add_value : bool
        True to add the values to the paths

    Returns
    -------
    differences : list
        Paths of the differences (empty: equal values)
    """
    found = _differences(left, right, name, is_add_value)
    ignore = set(ignore)
    return [path for path in found if path not in ignore]


def _differences(left, right, path, is_add_value):
    if left is None or right is None:
        return [] if left is right else [path + " None mismatch"]
    if _is_object(left):
        if type(right) is not type(left):
            return [f"type({path})"]
        return [
            difference
            for name in type(left).model_fields
            for difference in _differences(
                getattr(left, name),
                getattr(right, name),
                f"{path}.{name}",
                is_add_value,
            )
        ]
    if _holds_objects(left) and type(right) is type(left):
        if len(left) != len(right):
            return ["len(" + path + ")"]
        keys = left if isinstance(left, dict) else range(len(left))
        if isinstance(left, dict) and left.keys() != right.keys():
            return ["len(" + path + ")"]
        return [
            difference
            for key in keys
            for difference in _differences(
                left[key], right[key], f"{path}[{key}]", is_add_value
            )
        ]
    if values_equal(left, right):
        return []
    return [path + (f" (self={left}, other={right})" if is_add_value else "")]


def _is_object(value):
    return isinstance(value, PyleecanBase)


def _holds_objects(value):
    """True for a non empty list or dict holding objects."""
    items = value.values() if isinstance(value, dict) else value
    return isinstance(value, (list, tuple, dict)) and any(map(_is_object, items))
