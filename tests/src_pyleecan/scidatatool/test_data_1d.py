"""Data1D: the normalizations never None."""

import numpy as np

from pyleecan import load
from pyleecan._core.incomplete import incomplete_object
from pyleecan.scidatatool.data_1d import Data1D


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
