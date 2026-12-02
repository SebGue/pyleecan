"""Conversion of the .h5 files of v1 to .json files that v2 loads.

Needs h5py and numpy (``uvx --with h5py``), not pyleecan. The content stays the one of v1:
its older versions are updated when v2 loads the file. The arrays and the not finite numbers
are written with the markers of the v2 files (``pyleecan._core.io.encoding``).
"""

import json
import math
from base64 import b64encode
from pathlib import Path

MAX_LIST = 1000


def convert_file(path, output=None):
    """Convert a .h5 file.

    Parameters
    ----------
    path : str
        Path of the file
    output : str, optional
        Path of the .json file (default: next to the file)

    Returns
    -------
    output : Path
        Path of the file written
    """
    import h5py

    path = Path(path)
    output = Path(output) if output else path.with_suffix(".json")
    if output.exists():
        raise FileExistsError(f"{output} already exists")
    with h5py.File(path, "r") as file:
        data = read_group(file)
    output.write_text(json.dumps(encode(data), indent=2), encoding="utf-8")
    return output


def read_group(group):
    """Content (dict, or list saved item by item) of a group of v1."""
    if "length_list" in group.attrs:
        items = (group[f"list_{n}"] for n in range(group.attrs["length_list"]))
        return [read_item(item) for item in items]
    return {_key(key): read_item(item) for key, item in group.items()}


def _key(key):
    try:
        return int(key)
    except ValueError:
        return key.replace("\\x2F", "/")


def read_item(item):
    """Value of a group or of a dataset."""
    import numpy as np

    if hasattr(item, "items"):  # Group
        return read_group(item)
    value = item[()]
    if "array_list" in item.attrs:  # List saved as an array
        return value.tolist()
    if isinstance(value, np.ndarray):
        return value
    if isinstance(value, np.generic) and not isinstance(value, np.bytes_):
        value = value.item()
    if isinstance(value, bytes):
        value = value.decode("ISO-8859-2")
    return None if value == "NoneValue" else value


def encode(value):
    """JSON value, with the markers of the v2 files."""
    import numpy as np

    if isinstance(value, np.ndarray):
        return _encode_array(value)
    if isinstance(value, np.generic):
        return encode(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return {"__float__": repr(value)}
    if isinstance(value, complex):
        return {"__complex__": repr(value).strip("()")}
    if isinstance(value, bytes):
        return value.decode("ISO-8859-2")
    if isinstance(value, (list, tuple)):
        return [encode(item) for item in value]
    if isinstance(value, dict):
        if all(isinstance(key, str) for key in value):
            return {key: encode(item) for key, item in value.items()}
        items = [[key, encode(item)] for key, item in value.items()]
        return {"__items__": items}
    return value


def _encode_array(array):
    import numpy as np

    if array.dtype.kind in "SO":  # Texts
        return [encode(item) for item in array.tolist()]
    array = np.asarray(array)
    data = {"__array__": array.dtype.str, "shape": list(array.shape)}
    if array.size > MAX_LIST:
        data["data"] = b64encode(array.tobytes(order="C")).decode("ascii")
    elif array.dtype.kind in "fc":
        data["data"] = [
            item
            if isinstance(item, float) and math.isfinite(item)
            else repr(item).strip("()")
            for item in array.ravel().tolist()
        ]
    else:
        data["data"] = array.ravel().tolist()
    return data
