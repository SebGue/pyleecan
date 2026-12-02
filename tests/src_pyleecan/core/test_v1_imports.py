"""Errors of the v1 imports, targets of the migration map."""

import importlib
import inspect
import json
import subprocess
import sys
from importlib.util import find_spec, module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

from pyleecan._core import v1_imports
from pyleecan._core.class_lookup import LOOKUP
from pyleecan._core.v1_imports import V1Finder, V1ImportError, install, v1_names
from tests._test_paths import REPO_DIR

ROOT = REPO_DIR
TOOLS = ROOT / "tools" / "migration"
MAP = json.loads(
    (TOOLS / "pyleecan_migration" / "migration_map.json").read_text(encoding="utf-8")
)


@pytest.mark.parametrize(
    "statement, expected",
    [
        (
            "from pyleecan.Classes.SlotW11 import SlotW11",
            "SlotW11: from pyleecan.slot import SlotW11",
        ),
        (
            "from pyleecan.Classes import SlotW11",
            "SlotW11: from pyleecan.slot import SlotW11",
        ),
        ("import pyleecan.Classes.SlotW11", "from pyleecan.slot import SlotW11"),
        (
            "from pyleecan.Functions.load import load",
            "v2.\n  load: from pyleecan import load",
        ),
        (
            "from pyleecan.Methods.Slot.Slot import SlotCheckError",
            "from pyleecan.errors import SlotCheckError",
        ),
        (
            "from pyleecan.Functions.Plot import dict_2D",
            "from pyleecan.definitions import dict_2D",
        ),
        (
            "from pyleecan.Functions.FEMM.assign_FEMM_surface import assign_FEMM_surface",
            "method femm_pyleecan.assign_surface",
        ),
        (
            "from pyleecan.Functions.Electrical.comp_MTPA import comp_MTPA",
            "comp_MTPA: removed, it was written for an older EEC API",
        ),
        (
            "from pyleecan.GUI.Dialog.DMatLib.DMatLib import DMatLib",
            "module pyleecan.gui.dialog.d_mat_lib.d_mat_lib",
        ),
        ("from pyleecan.run_GUI import run_GUI", "module pyleecan.gui.run_gui"),
        ("from pyleecan.Classes.MySlot import MySlot", "if it is yours"),
        ("from pyleecan.Classes import *", "pyleecan.Classes"),
    ],
)
def test_message(statement, expected):
    with pytest.raises(V1ImportError) as error:
        exec(statement, {})  # noqa: S102
    message = str(error.value)
    assert expected in message
    assert "pyleecan-migrate" in message
    assert isinstance(error.value, ImportError)  # "try: ... except ImportError"


def test_v2_and_unknown_imports():
    from pyleecan.slot import SlotW11  # noqa: F401

    with pytest.raises(ModuleNotFoundError) as error:
        importlib.import_module("pyleecan.nothing")
    assert not isinstance(error.value, V1ImportError)
    with pytest.raises(ModuleNotFoundError) as error:
        importlib.import_module("nothing.Classes.SlotW11")
    assert not isinstance(error.value, V1ImportError)


def test_installed_once():
    install()
    assert sum(isinstance(finder, V1Finder) for finder in sys.meta_path) == 1


def test_table_not_read_without_error():
    """Importing pyleecan costs nothing more."""
    code = (
        "import pyleecan, pyleecan.slot\n"
        "from pyleecan._core import v1_imports\n"
        "assert v1_imports.v1_names.cache_info().currsize == 0\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_roots_not_in_v2():
    """Capitals count, even on Windows."""
    names = {path.stem for path in (ROOT / "src" / "pyleecan").iterdir()}
    assert not names & set(v1_imports.ROOTS)
    for module in v1_names():
        assert v1_imports.is_v1(module), module


def test_table_up_to_date():
    spec = spec_from_file_location("build_v1_imports", TOOLS / "build_v1_imports.py")
    build = module_from_spec(spec)
    spec.loader.exec_module(build)
    assert build.build() == v1_names()


def resolve(spec):
    """Import what an entry of the migration map gives."""
    if "to" in spec:
        module, _, name = spec["to"].partition(":")
        return getattr(importlib.import_module(module), name)
    holder, *names = (spec.get("method") or spec["class_constant"]).split(".")
    if "module" in spec:
        found = getattr(importlib.import_module(spec["module"]), holder)
    else:
        found = LOOKUP.import_class(holder)
    for name in names:
        found = getattr(found, name)
    return found


def test_targets_exist():
    """Everything the migration map gives exists in v2."""
    missing = {}
    for module, names in MAP["imports"].items():
        for name, spec in names.items():
            if "removed" in spec:
                continue
            try:
                resolve(spec)
            except (ImportError, AttributeError) as error:
                missing[f"{module}.{name}"] = repr(error)
    for module, target in MAP["modules"].items():
        if find_spec(target) is None:
            missing[module] = target
    for spec in MAP["classes"].values():
        for module in (spec["package"], spec["module"]):
            if not hasattr(importlib.import_module(module), spec["class"]):
                missing[spec["class"]] = module
    assert missing == {}


def test_method_arguments_exist():
    """The containers that the tool adds are arguments of the v2 methods."""
    missing = []
    for class_name, methods in MAP["methods"].items():
        cls = LOOKUP.import_class(MAP["classes"][class_name]["class"])
        for method, change in methods.items():
            function = getattr(cls, method, None)
            if function is None:
                missing.append(f"{class_name}.{method}")
                continue
            parameters = inspect.signature(function).parameters
            missing += [
                f"{class_name}.{method}({name})"
                for name in change.get("added", [])
                if name not in parameters
            ]
    assert missing == []
