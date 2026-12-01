"""Shared configuration of the tests."""

import os
import random
import shutil
import sys
from importlib.util import find_spec
from pathlib import Path

import pytest

RESULTS = Path(__file__).resolve().parent / "results"

# Before any import of pyleecan, matplotlib or Qt: no window, and the folder of the user
# (configuration, log, machines, results) is one of the tests
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
os.environ["PYLEECAN_USER_DIR"] = (RESULTS / "User").as_posix()


def pytest_sessionstart(session):
    """Start on empty result folders (GUI, save and load, folder of the user).

    The GUI tests check that their output files do not exist yet
    (``assert not isfile(...)``, ``makedirs``): the files left by a run
    stopped midway made the next run fail. Under pytest-xdist, only by the controller.
    """
    if os.environ.get("PYTEST_XDIST_WORKER"):
        return
    for name in ("GUI", "Save_Load", "User"):
        path = RESULTS / name
        if path.is_dir():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)


def has_femm():
    """FEMM is installed (Windows)."""
    if sys.platform != "win32":
        return False
    import winreg

    try:
        winreg.CloseKey(winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, "femm.ActiveFEMM"))
    except OSError:
        return False
    return True


TOOLS = {
    "femm": has_femm,
    "gmsh": lambda: find_spec("gmsh") is not None,
    "elmer": lambda: shutil.which("ElmerSolver") is not None,
}
"""{marker: is the tool available}"""


def pytest_collection_modifyitems(config, items):
    """Skip the tests whose tool is missing, mark the tests of the GUI."""
    missing = [name for name, is_available in TOOLS.items() if not is_available()]
    for item in items:
        if "gui" in item.path.parts:
            item.add_marker(pytest.mark.gui)
        for name in missing:
            if item.get_closest_marker(name):
                item.add_marker(pytest.mark.skip(reason=f"{name} is needed"))


@pytest.fixture(autouse=True)
def same_random_values():
    """The tests using random values get the same ones in every run."""
    import numpy as np

    random.seed(0)
    np.random.seed(0)


@pytest.fixture(autouse=True)
def close_figures():
    """The figures of a test are not kept in memory."""
    yield
    if "matplotlib.pyplot" in sys.modules:
        sys.modules["matplotlib.pyplot"].close("all")


@pytest.fixture(autouse=True)
def femm_marked(request, monkeypatch):
    """A test which is not marked "femm" does not start FEMM."""
    if request.node.get_closest_marker("femm"):
        return
    from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

    def openfemm(self, *args, **kwargs):
        pytest.fail("FEMM is started: the test needs the marker femm")

    monkeypatch.setattr(_FEMMHandler, "openfemm", openfemm)
