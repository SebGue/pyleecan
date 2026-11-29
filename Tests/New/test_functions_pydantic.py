"""Modules of the package, load and save of the machine files."""

import importlib
import re
from glob import glob
from os.path import basename, join

import pytest

from pyleecan.classes_common.equality import values_equal
from pyleecan.Classes_pydantic._pyleecan_model import PyleecanModel
from pyleecan.definitions import DATA_DIR, MAIN_DIR
from Tests.New._test_paths import package_modules

def module_names():
    for path in package_modules():
        parts = path.relative_to(MAIN_DIR).with_suffix("").parts
        yield ".".join(("pyleecan", *parts)).removesuffix(".__init__")


def test_no_dataclass_reference():
    """The dataclass implementation (deleted in Phase 2) is named nowhere"""
    pattern = re.compile(r"(Classes_new|Functions_new|GUI_new|backend_classes|dacite)\b")
    found = [
        f"{path.relative_to(MAIN_DIR)}:{number}"
        for path in package_modules()
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
        if pattern.search(line)
    ]
    assert not found


@pytest.mark.parametrize("module", list(module_names()))
def test_import(module):
    importlib.import_module(module)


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
    assert isinstance(pydantic_machine, PyleecanModel)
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
