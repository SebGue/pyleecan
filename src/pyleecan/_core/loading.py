"""What only the loading of saved data accepts (``from_dict``, ``load``).

- the keys which are not fields are ignored (fields removed since the file was saved),
- the None of the fields which are not optional are kept (``incomplete``),
- an object can be the name of a file, in the folder of the file being loaded (None
  if it is missing, in a list too).
"""

import os
from contextlib import contextmanager
from contextvars import ContextVar
from logging import getLogger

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
    return _FOLDER.get() is not None


def known_values(cls, data):
    """Data without the keys which are not fields."""
    keys = set(cls.model_fields)
    keys.update(info.alias for info in cls.model_fields.values() if info.alias)
    return {key: value for key, value in data.items() if key in keys}


def read_files(cls, data):
    """Data with the content of the files named for the objects."""
    values = {}
    for key, value in data.items():
        info = cls.model_fields.get(key)
        if info is not None and isinstance(value, str):
            if annotation_classes(info.annotation):
                value = _file_content(value)
        elif (
            info is not None
            and isinstance(value, list)
            and any(isinstance(item, str) for item in value)
            and holds_pyleecan_objects(info.annotation)
        ):
            value = [
                _file_content(item) if isinstance(item, str) else item for item in value
            ]
        values[key] = value
    return values


def pop_empty_items(cls, data):
    """Take the None (missing files) out of the lists of objects.

    Returns
    -------
    data, positions : dict, dict
        Data without them (a copy if there are some), {field: positions of the None}
    """
    positions = {}
    for key, value in data.items():
        if isinstance(value, list) and any(item is None for item in value):
            info = cls.model_fields.get(key)
            if info is not None and holds_pyleecan_objects(info.annotation):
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


def _file_content(path):
    """Content (dict) of a file named in the folder being loaded, or by its path.

    A missing file gives None (logged) when a folder is loaded.
    """
    from pyleecan._core.errors import LoadMissingFileError
    from pyleecan._core.io.load import load_init_dict

    folder = _FOLDER.get()
    in_folder = os.path.join(folder or "", path)
    try:
        return load_init_dict(in_folder if os.path.exists(in_folder) else path)[1]
    except LoadMissingFileError:
        if not folder:
            raise
        getLogger("Pyleecan").error("Load: file %s not found in %s", path, folder)
        return None
