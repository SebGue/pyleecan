"""Objects of every class, with a value in the fields which have no default"""

from collections.abc import Callable
from typing import Annotated, get_args, get_origin

import numpy as np


SAMPLES = {
    np.ndarray: lambda: np.array([1.5]),
    list: list,
    dict: dict,
    Callable: lambda: "lambda x: 2 * x",  # Source of a function: saved
}
"""Value of a required field, by type (1.5 for the others: the dimensions)"""


def sample(annotation):
    """Value accepted by a field without default"""
    origin = get_origin(annotation)
    if origin is Annotated:
        return sample(get_args(annotation)[0])
    kind = origin or annotation
    if str(kind) == "collections.abc.Callable":
        kind = Callable
    return SAMPLES.get(kind, lambda: 1.5)()


def new(cls, **values):
    """Object with the default values, and a value in the fields without default"""
    required = {
        name: sample(info.annotation)
        for name, info in cls.model_fields.items()
        if info.is_required()
    }
    return cls(**{**required, **values})
