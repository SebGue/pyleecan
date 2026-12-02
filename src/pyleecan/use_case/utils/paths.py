"""Values read or set by their path in an object ("mag.Tem_av", "input.Nt_tot", "output_list.0.mag.Tem_av")"""

from typing import Any

import numpy as np


def get_path(obj, path: str) -> Any:
    """Value at a path in an object: attributes, keys of the dictionaries, indices of the lists

    Parameters
    ----------
    obj : object
        Object read
    path : str
        Names separated by dots ("mag.Tem_av", "xoutput_dict.Tem_av.result", "output_list.0",
        "grid.Tem_av.0.1")

    Returns
    -------
    value : Any
        Value at the path
    """
    for part in path.split("."):
        obj = _child(obj, part, path)
    return obj


def set_path(obj, path: str, value) -> None:
    """Set the value at a path in an object (the objects on the path exist)

    Parameters
    ----------
    obj : object
        Object changed
    path : str
        Names separated by dots ("input.Nt_tot", "mag.Kmesh_fineness")
    value : Any
        Value set
    """
    *parents, last = path.split(".")
    for part in parents:
        obj = _child(obj, part, path)
    if obj is None:
        raise AttributeError(f"{path}: {'.'.join(parents)} is None")
    if isinstance(obj, dict):
        obj[last] = value
    elif isinstance(obj, list):
        obj[int(last)] = value
    else:
        # A misspelt field would be added silently to a pydantic object
        fields = getattr(type(obj), "model_fields", None)
        if fields is not None and last not in fields:
            raise AttributeError(f"{path}: {type(obj).__name__} has no field {last}")
        setattr(obj, last, value)


def _child(obj, part: str, path: str):
    """Attribute, key or item of an object"""
    if obj is None:
        raise AttributeError(f"{path}: None before {part}")
    if isinstance(obj, dict):
        return obj[part]
    if isinstance(obj, (list, tuple, np.ndarray)):
        return obj[int(part)]
    if not hasattr(obj, part):
        raise AttributeError(f"{path}: {type(obj).__name__} has no attribute {part}")
    return getattr(obj, part)
