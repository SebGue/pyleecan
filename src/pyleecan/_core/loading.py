"""What only the loading of saved data accepts (``Loader``).

- the keys which are not fields are ignored (fields removed since the file was saved),
- the None of the fields which are not optional are kept (``incomplete``),
- an object can be the name of a file, in the folder of the file being loaded (None
  if it is missing, in a list too), unless the field accepts strings
  (``UseCase.machines``: names of the library).
"""

import os
from contextlib import contextmanager
from contextvars import ContextVar
from logging import getLogger
from types import UnionType
from typing import Union, get_args, get_origin

from pyleecan._core.field_values import annotation_classes, holds_pyleecan_objects

_FOLDER: ContextVar[str | None] = ContextVar("pyleecan_load_folder", default=None)


@contextmanager
def loading(folder=None):
    """Load saved data in the block, the files it names being in the folder.

    folder: None for the one of the loading in progress.
    """
    token = _FOLDER.set(folder if folder is not None else _FOLDER.get() or "")
    try:
        yield
    finally:
        _FOLDER.reset(token)


def is_loading():
    """True while an object is loaded."""
    return _FOLDER.get() is not None


_NAMES: dict[type, tuple[frozenset[str], dict[str, bool]]] = {}
"""Names of the fields of each class, and of those holding objects, computed once"""


def _names(cls):
    """Names accepted by a class, and {field holding objects: accepts an object}."""
    names = _NAMES.get(cls)
    if names is None:
        fields = cls.model_fields
        known = {*fields, *(info.alias for info in fields.values() if info.alias)}
        objects = {
            name: bool(annotation_classes(info.annotation))
            for name, info in fields.items()
            if holds_pyleecan_objects(info.annotation)
            and not _accepts_str(info.annotation)
        }
        names = _NAMES[cls] = frozenset(known), objects
    return names


def known_values(cls, data):
    """Data without the keys which are not fields."""
    known = _names(cls)[0]
    return {key: value for key, value in data.items() if key in known}


def read_files(cls, data):
    """Data with the content of the files named for the objects."""
    values = dict(data)
    for key, is_object in _names(cls)[1].items():
        value = data.get(key)
        if isinstance(value, str):
            if is_object:
                values[key] = _file_content(value)
        elif isinstance(value, list) and any(isinstance(item, str) for item in value):
            values[key] = [
                _file_content(item) if isinstance(item, str) else item for item in value
            ]
    return values


def pop_empty_items(cls, data):
    """Take the None (missing files) out of the lists of objects.

    Returns
    -------
    data, positions : dict, dict
        Data without them (a copy if there are some), {field: positions of the None}
    """
    positions = {}
    for key in _names(cls)[1]:
        value = data.get(key)
        if isinstance(value, list) and any(item is None for item in value):
            positions[key] = [n for n, item in enumerate(value) if item is None]
    if positions:
        data = dict(data)
        for key in positions:
            data[key] = [item for item in data[key] if item is not None]
    return data, positions


def put_empty_items(obj, positions):
    """Put the None of the lists back, without validation."""
    for name, numbers in positions.items():
        items = getattr(obj, name)
        for number in numbers:
            items.insert(number, None)


def _accepts_str(annotation):
    """True if the field, or the items of its list, accept a string (not a file name)."""
    if annotation is str:
        return True
    if get_origin(annotation) in (Union, UnionType, list):
        return any(_accepts_str(option) for option in get_args(annotation))
    return False


def _file_content(path):
    """Content (dict) of a file named in the folder being loaded, or by its path.

    A missing file gives None (logged) when a folder is loaded.
    """
    from pyleecan._core.errors import LoadMissingFileError
    from pyleecan._core.io.loader import Loader

    folder = _FOLDER.get()
    in_folder = os.path.join(folder or "", path)
    try:
        return Loader.read(in_folder if os.path.exists(in_folder) else path)[1]
    except LoadMissingFileError:
        if not folder:
            raise
        getLogger("Pyleecan").error("Load: file %s not found in %s", path, folder)
        return None
