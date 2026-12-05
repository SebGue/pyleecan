"""Data: the error of a field not set names it."""

import numpy as np
import pytest

from pyleecan._core.errors import AxisError, CheckTypeError
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.scidatatool.data_time import DataTime


@pytest.mark.parametrize(
    "call,match",
    [
        (lambda: DataTime(symbol="B", unit="T"), "You must set axes, values"),
        (lambda: Data1D(name="time", unit="s"), "You must set values"),
        (lambda: DataLinspace(name="time"), "You must set initial"),
    ],
)
def test_field_not_set(call, match):
    """The constructor names the fields which must be given."""
    with pytest.raises(CheckTypeError, match=match):
        call()


def test_linspace_without_step():
    """A DataLinspace needs number, or final and step."""
    axis = DataLinspace(name="time", initial=0, final=1)
    with pytest.raises(AxisError, match="needs number, or final and step"):
        axis.get_length()


def test_axis_without_filter():
    """The filter methods of an axis without filter say so."""
    axis = Data1D(name="phase", unit="", values=np.array(["A", "B"]))
    with pytest.raises(AxisError, match="has no filter"):
        axis.get_filter({"phase": ["A"]})
