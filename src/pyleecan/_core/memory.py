"""Memory used by the values of the objects."""

from sys import getsizeof

import numpy as np


def size_of(value) -> int:
    """Size [bytes] of a value with its items (an object: with its fields).

    A value held twice is counted twice.
    """
    if isinstance(value, np.ndarray):
        return int(value.nbytes) + getsizeof(np.empty(0))  # A view too
    size = getsizeof(value)  # Fields of an object included (PyleecanModel.__sizeof__)
    if isinstance(value, (list, tuple, set)):
        return size + sum(map(size_of, value))
    if isinstance(value, dict):
        return size + sum(size_of(key) + size_of(item) for key, item in value.items())
    return size
