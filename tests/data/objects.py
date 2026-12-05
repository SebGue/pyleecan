"""Objects of every class, with a value in the fields which have no default."""

import types
from collections.abc import Callable
from typing import Annotated, Union, get_args, get_origin

import numpy as np

SAMPLES = {
    np.ndarray: lambda: np.array([1.5]),
    list: list,
    dict: dict,
    str: lambda: "name",
    Callable: lambda: "lambda x: 2 * x",  # Source of a function: saved
}
"""Value of a required field, by type (1.5 for the others: the dimensions)"""


def model_samples():
    """Value of a required field typed by a model (abstract ones: a child)."""
    # Imported when used: tests/data is imported by every test
    from pyleecan.import_data import ImportMatrixVal
    from pyleecan.scidatatool import Data1D, DataTime, VectorField

    def data():
        time = Data1D(name="time", unit="s", values=np.array([0.0, 1.0]))
        return DataTime(name="B", symbol="B", unit="T", axes=[time], values=np.ones(2))

    return {
        "DataND": data,
        "VectorField": lambda: VectorField(
            name="B", symbol="B", components={"radial": data()}
        ),
        "Import": lambda: ImportMatrixVal(value=np.ones(2)),
    }


def sample(annotation):
    """Value accepted by a field without default."""
    name = getattr(annotation, "__name__", "")
    models = model_samples()
    if name in models:
        return models[name]()
    origin = get_origin(annotation)
    if origin is Annotated or origin in (Union, types.UnionType):
        return sample(get_args(annotation)[0])  # A union: its first type
    kind = origin or annotation
    from pyleecan._core.pyleecan_model import (
        PyleecanModel,  # Imported when used, as model_samples
    )

    if isinstance(kind, type) and issubclass(kind, PyleecanModel):
        return new(kind)
    if str(kind) == "collections.abc.Callable":
        kind = Callable
    return SAMPLES.get(kind, lambda: 1.5)()


def new(cls, **values):
    """Object with the default values, and a value in the fields without default."""
    required = {
        name: sample(info.annotation)
        for name, info in cls.model_fields.items()
        if info.is_required()
    }
    return cls(**{**required, **values})
