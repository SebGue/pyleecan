"""Data1D: the normalizations never None."""

import numpy as np
import pytest

from pyleecan import load
from pyleecan._core.incomplete import incomplete_object
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_linspace import DataLinspace


def test_normalizations_none(tmp_path):
    """None is accepted and stored as {}: constructor, assignment, file."""
    values = np.arange(3.0)
    axis = Data1D(name="time", unit="s", values=values, normalizations=None)
    assert axis.normalizations == {}
    data = {"values": values, "normalizations": None}
    assert Data1D.model_validate(data).normalizations == {}
    assert incomplete_object(Data1D, normalizations=None).normalizations == {}

    axis = Data1D(name="time", unit="s", values=np.arange(3.0))
    axis.normalizations = None
    assert axis.normalizations == {}

    path = tmp_path / "axis.json"
    axis.save(str(path))
    text = path.read_text(encoding="utf-8")
    assert '"normalizations": {}' in text
    path.write_text(
        text.replace('"normalizations": {}', '"normalizations": null'), encoding="utf-8"
    )
    assert load(str(path)).normalizations == {}


@pytest.mark.parametrize("per, is_aper", [(8, False), (4, True)])
def test_axis_periodic_one_sample(per, is_aper):
    """One sample per period: the step of the axis kept (delta), the full axis rebuilt."""
    full = DataLinspace(
        name="time", unit="s", initial=0, final=0.01, number=8, include_endpoint=False
    )
    for axis in (full, Data1D(name="time", unit="s", values=full.get_values())):
        reduced = axis.get_axis_periodic(per, is_aper)
        assert reduced.get_values(is_smallestperiod=True).size == 1
        assert reduced.symmetries["delta"] == pytest.approx(0.00125)
        assert np.allclose(reduced.get_values(), full.get_values())
