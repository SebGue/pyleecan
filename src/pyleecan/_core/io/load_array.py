"""Loading of an array of any dimension from a csv file."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.logger_context import get_logger

if TYPE_CHECKING:
    pass


def load_array(file: str, sep: str = ":", delimiter: str = ",") -> np.ndarray | None:
    """Function to load numpy nD arrays. The data delimiter must be choosen correctly.
    Further the file must contain a header on the first line with the arrays shape.
    Example header: '# data: (2, 3, 4, 5)'.

    Parameters
    ----------

    file: str
        the file that should be loaded

    sep: str
        seperator that delimits the shape information in the header

    delimiter: str
        data delimiter

    Returns
    -------

    data: ndarray
        the loaded numpy array
    """
    # Load the array from disk
    with open(file, encoding="utf-8") as f:
        first_line = f.readline().strip()

    data = None
    if sep in first_line:
        try:
            tup_str = first_line.split(sep)[1][1:-1]
            shape = tuple(int(x) for x in tup_str.split(",") if x != "")
            data = np.loadtxt(file, delimiter=delimiter).reshape(shape)
        except Exception as error:  # noqa: BLE001 (not an array file: None, logged)
            get_logger().warning(f"load_array: {file} not read: {error}")

    return data
