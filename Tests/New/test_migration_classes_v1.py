"""Converter of the user classes (pyleecan_migration.classes) on the pyleecan classes.

Every CSV class of v1 is converted as a user class, and compared with the pydantic
class of pyleecan. Deleted at the switch with the CSV files.
"""

import copy
import csv
import importlib
import json
import sys
from glob import glob
from os.path import join
from pathlib import Path

import numpy as np
import pytest

from pyleecan.classes_common.class_lookup import NORMALIZATION_CLASS_NAMES
from pyleecan.Classes_pydantic import _legacy_model, _pyleecan_model
from pyleecan.Classes_pydantic._import import LOOKUP
from pyleecan.definitions import DATA_DIR, DOC_DIR, MAIN_DIR
from pyleecan.Functions_pydantic.load import load

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "tools" / "migration"))

from pyleecan_migration.classes import convert_classes, module_name  # noqa: E402
from pyleecan_migration.convert import MAP_PATH, MigrationMap  # noqa: E402

CSV_FILES = {path.stem: path for path in sorted(Path(DOC_DIR).rglob("*.csv"))}


def module(path):
    parts = list(Path(path).with_suffix("").parts)
    parts = parts[1:] if parts[0] == "src" else parts
    return ".".join(parts[:-1] if parts[-1] == "__init__" else parts)


def current_paths():
    """{v2 module: module of the branch}"""
    paths = {
        "pyleecan": "pyleecan.Functions_pydantic.load",
        "pyleecan.errors": "pyleecan.classes_common.errors",
        "pyleecan.model": "user_model",
    }
    with open(ROOT / "tools/migration/name_map.csv", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            if row["current"].endswith(".py") and row["final"].endswith(".py"):
                if row["action"] != "inline":
                    paths.setdefault(module(row["final"]), module(row["current"]))
    for old in json.loads(MAP_PATH.read_text(encoding="utf-8"))["classes"].values():
        name = old["package"].rpartition(".")[2]
        paths[old["package"]] = f"pyleecan.Classes_pydantic.{name}"
    return paths


@pytest.fixture(scope="module")
def converter(tmp_path_factory):
    """Function converting a class: (class, report)"""
    folder = tmp_path_factory.mktemp("user_classes")
    sys.path.insert(0, str(folder))
    (folder / "user_model.py").write_text(
        f"from {_legacy_model.__name__} import LegacyModel as PyleecanModel\n"
        f"from {_pyleecan_model.__name__} import Complex, NDArray\n"
    )
    data = json.loads(MAP_PATH.read_text(encoding="utf-8"))
    paths = current_paths()

    def convert(name):
        package = "user_" + module_name(name)
        if package not in sys.modules:
            convert.result[name] = convert_classes(
                [CSV_FILES[name]],
                [Path(MAIN_DIR) / "Methods"],
                folder / package,
                migration_map=MigrationMap(copy.deepcopy(data), paths),
                v1={"VERSION": ""},  # As a class of the user
            )[1].reports[name]
        found = importlib.import_module(f"{package}.{module_name(name)}")
        return getattr(found, name), convert.result[name]

    convert.result = {}
    yield convert
    sys.path.remove(str(folder))
    for name in [m for m in sys.modules if m.startswith("user_")]:
        del sys.modules[name]
    for name in convert.result:
        LOOKUP.user_classes.pop(name, None)


@pytest.mark.parametrize("name", CSV_FILES)
def test_class(converter, name):
    """Same fields, same methods"""
    cls, report = converter(name)
    reference = LOOKUP.import_class(NORMALIZATION_CLASS_NAMES.get(name, name))
    assert set(cls.model_fields) == set(reference.model_fields)
    for key, field in cls.model_fields.items():
        expected = reference.model_fields[key]
        annotation = str(field.annotation).replace(cls.__module__, reference.__module__)
        assert annotation == str(expected.annotation), key
        assert str(field.metadata) == str(expected.metadata), key
        assert field.json_schema_extra == expected.json_schema_extra, key
        assert field.alias == expected.alias, key
        value = field.get_default(call_default_factory=True)
        other = expected.get_default(call_default_factory=True)
        assert type(value) is type(other), key
        if not hasattr(value, "model_fields"):
            assert repr(value) == repr(other), key
    skipped = [item for item in report.todo if item["kind"] == "method"]
    assert not [item for item in skipped if "not found" in item["message"]]


def test_unchanged():
    """The classes of pyleecan are not converted in a fork that did not change them"""
    files, converter = convert_classes(
        [DOC_DIR], [Path(MAIN_DIR) / "Methods"], package="my_package"
    )
    assert len(converter.unchanged) == len(CSV_FILES)
    assert list(files) == ["__init__.py"]


def machine_objects():
    """Slots and holes of the reference machines: {class: (object, lamination)}"""
    found = {}
    for path in sorted(glob(join(DATA_DIR, "Machine", "*.json"))):
        machine = load(path)
        for lam in (machine.stator, machine.rotor):
            for obj in (getattr(lam, "slot", None), *(getattr(lam, "hole", None) or [])):
                if obj is not None:
                    found.setdefault(type(obj).__name__, (obj, lam))
    return found


OBJECTS = machine_objects()

METHODS = (
    "check",
    "comp_surface",
    "comp_surface_active",
    "comp_surface_opening",
    "comp_height",
    "comp_height_active",
    "comp_angle_opening",
    "comp_radius",
    "build_geometry",
    "get_surface_active",
)


def values(result):
    """Numbers of a result (lines and surfaces: their points)"""
    if isinstance(result, (list, tuple)):
        return [value for item in result for value in values(item)]
    if hasattr(result, "get_lines"):
        return values(result.get_lines())
    if hasattr(result, "get_begin"):
        return [result.get_begin(), result.get_end()]
    if isinstance(result, dict):
        return values(list(result.values()))
    return [] if result is None else [result]


@pytest.mark.parametrize("name", OBJECTS)
def test_methods(converter, name):
    """The converted methods compute the same values, the containers being given"""
    obj, lam = OBJECTS[name]
    cls, _ = converter(name)
    user = cls(**{key: getattr(obj, key) for key in type(obj).model_fields})
    user_lam = lam.model_copy()
    if hasattr(lam, "hole"):  # A hole looks for its place in the lamination
        user_lam.hole = [user if hole is obj else hole for hole in lam.hole]
    count = 0
    for method in METHODS:
        if not hasattr(obj, method):
            continue
        function = getattr(type(obj), method)
        names = function.__code__.co_varnames[: function.__code__.co_argcount]
        arguments = {"lam": lam} if "lam" in names else {}
        try:
            expected = getattr(obj, method)(**arguments)
        except Exception as error:
            # (an argument required, a machine without this method)
            assert not isinstance(error, AssertionError)
            continue
        if arguments:
            arguments = {"lam": user_lam}
        result = getattr(user, method)(**arguments)
        np.testing.assert_allclose(
            np.array(values(result), dtype=complex),
            np.array(values(expected), dtype=complex),
            err_msg=method,
        )
        count += 1
    assert count >= 3
