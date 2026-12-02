"""Exact round trip of the files, for every kind of value."""

from pyleecan._core.incomplete import incomplete_object
import gzip
import json
import math
from pathlib import Path

import numpy as np
import orjson
import pytest

from pyleecan._core.errors import FormatError, LoadMissingFileError
from pyleecan._core.functions import SourceFunction
from pyleecan._core.io.encoding import MAX_LIST, decode, encode
from pyleecan._core.io.load import library_path, load, load_dict, load_list
from pyleecan._core.io.saver import save
from pyleecan.definitions import DATA_DIR
from pyleecan.import_data import ImportMatrixVal
from pyleecan.machine import LamSlotWind
from pyleecan.post import PostFunction
from pyleecan.scidatatool import Data1D, DataTime
from pyleecan.simulation import DataKeeper
from pyleecan.slot import SlotW10, SlotW11

SPECIAL = [0.0, -0.0, 0.1, 1 / 3, 5e-324, 1.7976931348623157e308]
NOT_FINITE = [math.nan, math.inf, -math.inf]


def round_trip(value):
    return decode(orjson.loads(orjson.dumps(encode(value))))


def same(left, right):
    """Same type, same bits (NaN and -0.0 too)."""
    if type(left) is not type(right):
        return False
    if isinstance(left, float):
        return np.float64(left).tobytes() == np.float64(right).tobytes()
    if isinstance(left, complex):
        return same(left.real, right.real) and same(left.imag, right.imag)
    if isinstance(left, (list, tuple)):
        return len(left) == len(right) and all(map(same, left, right))
    if isinstance(left, dict):
        return list(left) == list(right) and all(same(left[k], right[k]) for k in left)
    return left == right


VALUES = [
    None,
    True,
    0,
    -(2**63),
    2**63,
    2**200,
    "",
    'é"\\\n\t<DATA_DIR>/x',
    *SPECIAL,
    *NOT_FINITE,
    1 + 2j,
    complex(-0.0, math.inf),
    complex(math.nan, 1),
    [1, [2.5, None], "a"],
    (1, 2.0, ("a",)),
    {"a": [1, {"b": math.inf}]},
    {1: "a", 2.5: "b", (1, 2): "c", None: "d"},
    {"__float__": "not a marker", "x": 1},
    {"__array__": 1},
    [],
    {},
    (),
]


@pytest.mark.parametrize("value", VALUES, ids=repr)
def test_value(value):
    assert same(round_trip(value), value)


def test_numpy_scalars():
    assert round_trip(np.float64(0.1)) == 0.1
    assert round_trip(np.int32(3)) == 3
    assert round_trip(np.bool_(True)) is True
    assert math.isnan(round_trip(np.float32("nan")))


ARRAYS = {
    "float": np.array([*SPECIAL, *NOT_FINITE]),
    "float32": np.array([0.1, np.nan], dtype=np.float32),
    "complex": np.array([1 + 2j, complex(np.nan, -np.inf), -0.0j]),
    "complex64": np.array([0.1 + 2j], dtype=np.complex64),
    "int": np.array([[1, -2], [3, 2**62]]),
    "int8": np.array([1, -128], dtype=np.int8),
    "uint64": np.array([2**64 - 1], dtype=np.uint64),
    "bool": np.array([True, False]),
    "str": np.array(["a", "été", ""]),
    "empty": np.zeros((0, 3)),
    "scalar": np.array(3.5),
    "3d": np.arange(24.0).reshape(2, 3, 4),
    "fortran": np.asfortranarray(np.arange(6.0).reshape(2, 3)),
    "big endian": np.array([1.5, 2.5], dtype=">f8"),
    "object": np.array([1, "a", None, [1.5]], dtype=object),
    "large": np.random.default_rng(1).random((40, 50)),
    "large complex": np.full(MAX_LIST + 1, complex(np.nan, 1)),
    "large int": np.arange(MAX_LIST + 1, dtype=np.int32),
    "transposed": np.arange(3000.0).reshape(30, 100).T,
}


@pytest.mark.parametrize("name", ARRAYS)
def test_array(name):
    array = ARRAYS[name]
    loaded = round_trip(array)
    assert loaded.dtype == array.dtype and loaded.shape == array.shape
    if array.dtype.hasobject:
        assert loaded.tolist() == array.tolist()
    else:
        assert loaded.tobytes() == array.tobytes()
    assert loaded.flags.writeable


def test_array_readable_or_compact():
    assert encode(np.array([1.5, np.nan]))["data"] == [1.5, "nan"]
    assert isinstance(encode(np.zeros(MAX_LIST))["data"], list)
    assert isinstance(encode(np.zeros(MAX_LIST + 1))["data"], str)


OBJECTS = [
    ImportMatrixVal(value=np.array([1.0, np.nan, np.inf])),
    ImportMatrixVal(value=np.array([[1 + 2j, np.nan]])),
    ImportMatrixVal(value=np.random.default_rng(2).random((100, 100))),
    LamSlotWind(slot=SlotW10(W0=1 / 3), L1=math.inf),
    PostFunction(run="lambda x: x + 2"),
    DataKeeper(result=[1, 2.5, None, (1, 2), np.array([1.0]), SlotW10(), "a", 1j]),
    DataTime(axes=[Data1D(name="time", values=np.linspace(0, 1, 5))], values=np.ones(5)),
]


@pytest.mark.parametrize("obj", OBJECTS, ids=lambda obj: type(obj).__name__)
def test_object(obj, tmp_path):
    path = (tmp_path / "obj.json").as_posix()
    obj.save(path)
    assert load(path) == obj
    assert type(obj).model_validate_json(obj.model_dump_json()) == obj
    assert type(obj).model_validate(obj.model_dump()) == obj


def test_not_saved_value(caplog):
    data = encode(DataKeeper(result=[lambda x: x]))
    assert data["result"] == [None]


def test_function_by_its_source():
    function = round_trip(SourceFunction("lambda x: 2 * x"))
    assert function(3) == 6


def test_header(tmp_path):
    path = tmp_path / "slot.json"
    SlotW10().save(path.as_posix())
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["__class__"] == "SlotW10" and data["__format__"] == 2
    assert data["__version__"].startswith("pyleecan_") and data["__save_date__"]


def test_interrupted_save_keeps_the_file(tmp_path, monkeypatch):
    path = tmp_path / "slot.json"
    SlotW10(W0=1e-3).save(path.as_posix())
    monkeypatch.setattr("os.replace", lambda *args: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        SlotW10(W0=2e-3).save(path.as_posix())
    monkeypatch.undo()
    assert load(path.as_posix()).W0 == 1e-3
    assert [item.name for item in tmp_path.iterdir()] == ["slot.json"]


def test_collections(tmp_path):
    path = (tmp_path / "objects.json").as_posix()
    objects = [SlotW10(W0=1e-3), [incomplete_object(SlotW11), None], {"a": LamSlotWind()}, (1, 2)]
    save(objects, path)
    assert load_list(path) == objects
    save({"a": objects[0], "b": [objects[2]]}, path)
    assert load_dict(path) == {"a": objects[0], "b": [objects[2]]}


# --- v1


def test_v1_not_finite(tmp_path):
    """v1 (json module) wrote NaN and Infinity, and lists for the arrays."""
    path = tmp_path / "matrix.json"
    path.write_text('{"__class__": "ImportMatrixVal", "value": [1.0, NaN, -Infinity]}')
    value = load(path.as_posix()).value
    assert value[0] == 1 and math.isnan(value[1]) and value[2] == -math.inf


def test_v1_gz_and_bom(tmp_path):
    content = Path(library_path("machine", "Toyota_Prius")).read_bytes()
    machine = load(Path(library_path("machine", "Toyota_Prius")).as_posix())
    (tmp_path / "gz.json.gz").write_bytes(gzip.compress(content))
    (tmp_path / "bom.json").write_bytes(b"\xef\xbb\xbf" + content)
    assert load((tmp_path / "gz.json.gz").as_posix()) == machine
    assert load((tmp_path / "gz").as_posix()) == machine
    assert load((tmp_path / "bom.json").as_posix()) == machine


@pytest.mark.parametrize("name", ["a.h5", "a.pkl"])
def test_other_formats(name, tmp_path):
    path = (tmp_path / name).as_posix()
    with pytest.raises(FormatError, match=name[1:].replace(".", r"\.")):
        load(path)
    with pytest.raises(FormatError):
        SlotW10().save(path)
    with pytest.raises(FormatError):
        SlotW10().save((tmp_path / "a.json.gz").as_posix())


def test_load_errors(tmp_path):
    with pytest.raises(LoadMissingFileError):
        load((tmp_path / "missing.json").as_posix())
    (tmp_path / "bad.json").write_text("{")
    with pytest.raises(ValueError, match="bad.json"):
        load((tmp_path / "bad.json").as_posix())


def test_load_data():
    """Data of an object instead of a file."""
    slot = load({"__class__": "SlotW10", "W0": 1e-3, "removed": 1, "H0": None})
    assert slot.W0 == 1e-3 and slot.H0 is None
