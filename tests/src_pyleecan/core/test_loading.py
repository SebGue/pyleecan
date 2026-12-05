"""What only the loading of saved data accepts."""

import pytest

from pyleecan._core.errors import CheckTypeError
from pyleecan._core.io.encoding import encode
from pyleecan._core.io.load import load
from pyleecan._core.io.loader import Loader
from pyleecan._core.loading import is_loading, loading
from pyleecan.geometry import Segment
from pyleecan.machine import LamHole, LamSlotWind
from pyleecan.magnetics import MagFEMM
from pyleecan.slot import HoleM50, SlotW10
from pyleecan.use_case import UseCaseSimu


def test_context():
    assert not is_loading()
    with loading("folder"):
        assert is_loading()
        with loading():  # Nested objects: same folder
            assert is_loading()
    assert not is_loading()


def test_unknown_keys():
    data = encode(SlotW10(W0=1e-3))
    data.update({"__version__": "pyleecan_1.5.2", "removed_field": 1})
    assert load(data).W0 == 1e-3
    with pytest.raises(TypeError, match="__version__"):  # Not loaded: refused
        SlotW10.model_validate(data)
    with pytest.raises(TypeError, match="__version__"):
        LamSlotWind(slot=data)
    assert load({"__class__": "LamSlotWind", "slot": data}).slot.W0 == 1e-3


def test_file_of_an_object(tmp_path):
    path = (tmp_path / "slot.json").as_posix()
    SlotW10(W0=1e-3).save(path)
    with pytest.raises(CheckTypeError):  # Not loaded: refused
        LamSlotWind(slot=path)
    data = encode(LamSlotWind())
    data["slot"] = "slot.json"
    lam = Loader.build(data, tmp_path.as_posix())
    assert lam.slot == SlotW10(W0=1e-3)


def test_missing_item_of_a_list(tmp_path):
    """None in its place: the other holes keep their position."""
    data = encode(LamHole(hole=[HoleM50(W0=1e-3), HoleM50(W0=2e-3)]))
    data["hole"][0] = "missing.json"
    lam = Loader.build(data, tmp_path.as_posix())
    assert lam.hole[0] is None
    assert lam.hole[1].W0 == 2e-3
    with pytest.raises(CheckTypeError):  # Not loaded: refused
        LamHole(hole=[None])


def test_v1_complex():
    """A number is stored as a complex, v1 files have "0" or 0."""
    assert type(Segment(begin=0, end=1).begin) is complex
    for value in ("0", "0j", 0, 0.0):
        data = {"__class__": "Segment", "begin": value, "end": "1+2j"}
        segment = load(data)
        assert segment.begin == 0 and segment.end == 1 + 2j


def test_machine_files_load_outside_the_context(tmp_path):
    path = (tmp_path / "lam.json").as_posix()
    LamSlotWind(L1=0.1).save(path)
    assert load(path).L1 == 0.1
    assert not is_loading()


def test_strings_kept(tmp_path):
    """Strings of fields accepting them are values, not names of files."""
    case = UseCaseSimu(name="case", machines=["Toyota_Prius"])
    case.save(tmp_path / "case.json")
    assert load(tmp_path / "case.json").machines == ["Toyota_Prius"]  # Library name
    mag = MagFEMM(solution_list=["B", "A_z^{element}"])
    mag.save(tmp_path / "mag.json")
    loaded = load(tmp_path / "mag.json")
    assert loaded.solution_list == ["B", "A_z^{element}"]  # Literal
