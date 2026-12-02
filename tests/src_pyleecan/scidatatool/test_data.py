"""Data: the error of a field not set names it"""

import pytest

from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.scidatatool.data_time import DataTime


@pytest.mark.parametrize(
    "call,name",
    [
        (lambda: DataTime(symbol="B", unit="T").get_along("time"), "axes"),
        (lambda: Data1D(name="time", unit="s").get_values(), "values"),
        (lambda: DataLinspace(name="time").get_length(), "step"),
    ],
)
def test_field_not_set(call, name):
    """The error tells the field which must be set"""
    with pytest.raises(ValueError, match=f"You must set {name}"):
        call()
