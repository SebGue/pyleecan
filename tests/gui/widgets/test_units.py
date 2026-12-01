"""Units of the GUI: ordinary classes, not found by the class lookup."""

import subprocess
import sys

import pytest

from pyleecan._core.class_lookup import LOOKUP
from pyleecan.gui.utils.units import GUIOption, Unit


@pytest.mark.parametrize(
    "unit, value, value2, name, name2",
    [(Unit(), 0.5, 0.5, "m", "m²"), (Unit(unit_m=1, unit_m2=1), 500, 5e5, "mm", "mm²")],
)
def test_unit(unit, value, value2, name, name2):
    assert (unit.get_m(0.5), unit.get_m2(0.5)) == (value, value2)
    assert (unit.set_m(value), unit.set_m2(value2)) == (0.5, 0.5)
    assert (unit.get_m_name(), unit.get_m2_name()) == (name, name2)
    assert unit.get_m(None) is None and unit.get_m2(None) is None


def test_options_not_shared():
    assert GUIOption().unit == Unit() and GUIOption().unit is not GUIOption().unit


def test_class_lookup_without_qt():
    assert LOOKUP.find_class("Unit") is None and LOOKUP.find_class("GUIOption") is None
    code = """
import sys
from pyleecan._core.class_info import ClassInfo
ClassInfo()
assert not [name for name in sys.modules if name.startswith(("PySide6", "pyleecan.gui"))]
"""
    subprocess.run([sys.executable, "-c", code], check=True)
