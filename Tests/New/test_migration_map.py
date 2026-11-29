"""Migration map v1 -> v2 (tools/migration/migration_map.json)."""

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[2] / "tools" / "migration" / "build_migration_map.py"


@pytest.fixture(scope="module")
def built():
    spec = importlib.util.spec_from_file_location("build_migration_map", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    data, problems = module.build()
    return module, data, problems


def test_targets_exist(built):
    """Every v1 name has a target, existing in the current code"""
    assert built[2] == []


def test_written(built):
    module, data, _ = built
    written = module.MAP_PATH.read_text(encoding="utf-8")
    assert written == module.render(data), "run tools/migration/build_migration_map.py"


@pytest.mark.parametrize(
    "module, name, expected",
    [
        ("pyleecan.Classes.SlotW11", "SlotW11", {"to": "pyleecan.slot:SlotW11"}),
        ("pyleecan.Classes.Norm_ref", "Norm_ref", {"to": "pyleecan.scidatatool:NormRef"}),
        ("SciDataTool", "DataTime", {"to": "pyleecan.scidatatool:DataTime"}),
        ("pyleecan.Functions.load", "load", {"to": "pyleecan:load"}),
        (
            "pyleecan.Functions.Geometry.inter_line_line",
            "inter_line_line",
            {"to": "pyleecan.utils.geometry:inter_line_line"},
        ),
        (
            "pyleecan.Methods.Slot.Slot",
            "SlotCheckError",
            {"to": "pyleecan.errors:SlotCheckError"},
        ),
        (
            "pyleecan.Functions.Winding.reverse_wind_mat",
            "reverse_wind_mat",
            {"method": "Winding.reverse_wind_mat", "static": True},
        ),
    ],
)
def test_imports(built, module, name, expected):
    assert built[1]["imports"][module][name] == expected


def test_methods(built):
    """Only container arguments are added"""
    data = built[1]
    assert data["methods"]["SlotW11"]["comp_surface"] == {"added": ["lam"]}
    for changes in data["methods"].values():
        for change in changes.values():
            assert set(change) <= {"added", "required"}
            assert set(change.get("added", ())) <= set(data["containers"])


def test_classes(built):
    slot = built[1]["classes"]["SlotW11"]
    assert slot["package"] == "pyleecan.slot"
    assert slot["parameters"][:2] == ["W0", "H0"] and slot["removed"] == []
