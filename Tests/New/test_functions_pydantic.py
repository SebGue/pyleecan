"""Functions_pydantic: functions of the pydantic classes (hand-written)."""

import importlib
import re
from glob import glob
from os.path import basename, join
from pathlib import Path

import pytest

from pyleecan.classes_common.equality import values_equal
from pyleecan.definitions import DATA_DIR, MAIN_DIR

ROOT = Path(MAIN_DIR)


def _modules(package):
    """Python modules of a function package."""
    modules = []
    for path in sorted((ROOT / package).rglob("*.py")):
        relative = path.relative_to(ROOT / package)
        if "__pycache__" in relative.parts:
            continue
        parts = list(relative.with_suffix("").parts)
        if parts[-1] == "__init__":
            parts = parts[:-1]
        modules.append(".".join(parts))
    return modules


@pytest.mark.parametrize("package", 
    [
        "Functions_pydantic",
        "Classes_pydantic",
        "GUI_pydantic",
        "Methods_new",
        "classes_common",
    ],
)
def test_no_dataclass_reference(package):
    """The dataclass implementation (deleted in Phase 2) is named nowhere"""
    pattern = re.compile(r"(Classes_new|Functions_new|GUI_new|backend_classes|dacite)\b")
    found = [
        f"{path.relative_to(ROOT)}:{number}"
        for path in (ROOT / package).rglob("*.py")
        if "__pycache__" not in path.parts
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
        if pattern.search(line)
    ]
    assert not found


@pytest.mark.parametrize("module", _modules("Functions_pydantic"))
def test_import(module):
    importlib.import_module("pyleecan.Functions_pydantic." + module if module else "pyleecan.Functions_pydantic")


@pytest.mark.parametrize(
    "path",
    sorted(glob(join(DATA_DIR, "Machine", "*.json"))),
    ids=lambda path: basename(path),
)
def test_load_machine_like_legacy(path):
    """A machine file loads the same with the legacy and the pydantic load"""
    load_legacy = pytest.importorskip("pyleecan.Functions.load").load
    from pyleecan.Functions_pydantic.load import load as load_pydantic

    reference = load_legacy(path).as_dict()
    pydantic_machine = load_pydantic(path)
    assert type(pydantic_machine).__module__.startswith("pyleecan.Classes_pydantic.")
    assert values_equal(pydantic_machine.as_dict(), reference)


def test_save_load_round_trip(tmp_path):
    """obj.save uses the functions of its own package"""
    from pyleecan.Functions_pydantic.load import load

    machine = load(join(DATA_DIR, "Machine", "Toyota_Prius.json"))
    path = str(tmp_path / "machine.json")
    machine.save(path)
    loaded = load(path)
    assert type(loaded) is type(machine)
    assert values_equal(loaded.as_dict(), machine.as_dict())
