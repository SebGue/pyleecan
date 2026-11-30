"""What only the loading of saved data accepts."""

import pytest

from pyleecan._core.errors import CheckTypeError
from pyleecan._core.io.load import load
from pyleecan._core.loading import is_loading, loading
from pyleecan.geometry import Segment
from pyleecan.machine import LamHole, LamSlotWind
from pyleecan.slot import HoleM50, SlotW10


def test_context():
    assert not is_loading()
    with loading("folder"):
        assert is_loading()
        with loading():  # Nested objects: same folder
            assert is_loading()
    assert not is_loading()


def test_unknown_keys():
    data = SlotW10(W0=1e-3).as_dict()
    data.update({"__version__": "pyleecan_1.5.2", "removed_field": 1})
    assert SlotW10.from_dict(data).W0 == 1e-3
    with pytest.raises(TypeError, match="__version__"):  # Not loaded: refused
        SlotW10.model_validate(data)
    with pytest.raises(TypeError, match="__version__"):
        LamSlotWind(slot=data)
    assert LamSlotWind.from_dict({"slot": data}).slot.W0 == 1e-3


def test_file_of_an_object(tmp_path):
    path = (tmp_path / "slot.json").as_posix()
    SlotW10(W0=1e-3).save(path)
    with pytest.raises(CheckTypeError):  # Not loaded: refused
        LamSlotWind(slot=path)
    data = LamSlotWind().as_dict()
    data["slot"] = "slot.json"
    lam = LamSlotWind.from_dict(data, base_path=tmp_path.as_posix())
    assert lam.slot == SlotW10(W0=1e-3)


def test_missing_item_of_a_list(tmp_path):
    """None in its place: the other holes keep their position."""
    data = LamHole(hole=[HoleM50(W0=1e-3), HoleM50(W0=2e-3)]).as_dict()
    data["hole"][0] = "missing.json"
    lam = LamHole.from_dict(data, base_path=tmp_path.as_posix())
    assert lam.hole[0] is None
    assert lam.hole[1].W0 == 2e-3
    with pytest.raises(CheckTypeError):  # Not loaded: refused
        LamHole(hole=[None])


def test_v1_complex():
    """A number is stored as a complex, v1 files have "0" or 0."""
    assert type(Segment(begin=0, end=1).begin) is complex
    for value in ("0", "0j", 0, 0.0):
        data = {"__class__": "Segment", "begin": value, "end": "1+2j"}
        segment = Segment.from_dict(data)
        assert segment.begin == 0 and segment.end == 1 + 2j


def test_machine_files_load_outside_the_context(tmp_path):
    path = (tmp_path / "lam.json").as_posix()
    LamSlotWind(L1=0.1).save(path)
    assert load(path).L1 == 0.1
    assert not is_loading()
