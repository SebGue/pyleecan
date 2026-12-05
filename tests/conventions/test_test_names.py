"""Test modules of tests/src_pyleecan named after the module they test: test_<module>[_<feature>].py."""

from pathlib import Path

from pyleecan.definitions import MAIN_DIR
from tests.data import TEST_DIR

TESTS = Path(TEST_DIR) / "src_pyleecan"
"""Mirror of src/pyleecan"""

TO_RENAME = {
    "core/test_classes_common.py",
    "core/test_compare.py",
    "core/test_copy.py",
    "core/test_every_class.py",
    "core/test_field_missing_error.py",
    "core/test_library.py",
    "core/test_save_load.py",
    "core/test_save_load_array.py",
    "core/test_small_packages_review.py",
    "core/test_target_bases.py",
    "core/test_user_class.py",
    "core/test_user_dir.py",
    "geometry/test_geometry_review.py",
    "interfaces/motorcad/test_converter_review.py",
    "machine/test_containers.py",
    "machine/test_lam_meth.py",
    "machine/test_lsrpm_plot.py",
    "machine/test_plot_axis.py",
    "machine/test_resistance_inductance.py",
    "machine/test_wind_schematics.py",
    "slot/test_implicit_none_returns.py",
    "slot/test_plot_schematics.py",
    "slot/test_rounding.py",
    "vendor/test_vendor.py",
}
"""Tests over several modules, to split or rename (docs/v2/backlog.md, Step 12); no file added here"""


def test_names():
    """Each test module (GUI apart) starts with the name of a module of the package."""
    modules = {path.stem for path in Path(MAIN_DIR).rglob("*.py")}
    wrong = set()
    for path in TESTS.rglob("test_*.py"):
        name = path.relative_to(TESTS).as_posix()
        if name.startswith("gui/"):
            continue
        stem = path.stem.removeprefix("test_")
        if not any(
            stem == module or stem.startswith(module + "_") for module in modules
        ):
            wrong.add(name)
    assert wrong - TO_RENAME == set(), "test_<module>[_<feature>].py"
    assert TO_RENAME - wrong == set(), "renamed: to remove from TO_RENAME"
