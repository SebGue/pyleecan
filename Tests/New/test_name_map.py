"""Table old -> new name of every file (tools/migration/name_map.csv)."""

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[2] / "tools" / "migration" / "build_name_map.py"


@pytest.fixture(scope="module")
def name_map():
    spec = importlib.util.spec_from_file_location("build_name_map", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    "name, expected",
    [
        ("PWSlot10", "pw_slot10"),
        ("DMachineSetup", "d_machine_setup"),
        ("Ui_PHoleM52R", "ui_p_hole_m52r"),
        ("test_SlotW11_2_meth", "test_slot_w11_2_meth"),
        ("test_HoleMLSRPM", "test_hole_m_lsrpm"),
        ("test_ElecLUTdq", "test_elec_lut_dq"),
        ("SciDataTool", "scidatatool"),
        ("test_curve_B(H)", "test_curve_bh"),
    ],
)
def test_snake_case(name_map, name, expected):
    assert name_map.snake_case(name) == expected


def test_table(name_map):
    """Every file placed once, no collision, no capital; the table is written"""
    rows = name_map.build()
    assert name_map.problems(rows) == []
    written = name_map.CSV_PATH.read_text(encoding="utf-8")
    assert written == name_map.render(rows), "run tools/migration/build_name_map.py"
