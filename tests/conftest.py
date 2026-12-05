"""Shared configuration of the tests."""

import logging
import os
import random
import shutil
import sys
from importlib.util import find_spec
from tempfile import mkdtemp

import pytest

# Before any import of pyleecan, matplotlib or Qt: no window, and the folder of the user
# (configuration, log, machines, results) is a temporary one, removed at the end of the run
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
USER_DIR = mkdtemp(prefix="pyleecan_tests_")
os.environ["PYLEECAN_USER_DIR"] = USER_DIR.replace("\\", "/")


EXIT_STATUS = {"value": 0}
"""Exit status of the session, for the end of the process (Python 3.11)"""


def pytest_collection_finish(session):
    """Backend of pyplot back to Agg after the collection.

    The modules of the GUI import ``matplotlib.backends.backend_qtagg``, which makes "qtagg" the
    backend of pyplot: without a display (CI), the figures of the tests run after them failed
    (``ImportError: Cannot load backend 'qtagg' ... 'headless' is currently running``). The GUI
    uses the Qt canvas classes directly, not the backend of pyplot.
    """
    if (
        "matplotlib" in sys.modules
        and os.environ.get("MPLBACKEND", "").lower() == "agg"
    ):
        import matplotlib

        matplotlib.use("Agg")


def pytest_sessionfinish(session, exitstatus):
    """Keep the exit status of the session."""
    EXIT_STATUS["value"] = int(exitstatus)


@pytest.hookimpl(trylast=True)
def pytest_unconfigure(config):
    """Remove the folder of the user (its log file is closed first).

    Python 3.11: the process then ends without the shutdown of Python. After the 8 GUI FEMM tests
    together, Python 3.11 on Linux aborted in its shutdown, the results already written
    (bool_dealloc: a C extension releases True or False once too often while the objects left are
    freed; not found, docs/v2/backlog.md). True and False are never freed from Python 3.12.
    """
    logging.shutdown()
    shutil.rmtree(USER_DIR, ignore_errors=True)
    if sys.version_info < (3, 12):
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(EXIT_STATUS["value"])


def has_femm():
    """FEMM 4.2 or 5.0 is installed."""
    from pyleecan.interfaces.femm.femm5_handler import find_femm5
    from pyleecan.interfaces.femm.handlers import has_femm42

    return has_femm42() or find_femm5() is not None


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
    from pyleecan.interfaces.femm.handlers import HANDLERS

    def openfemm(self, *args, **kwargs):
        pytest.fail("FEMM is started: the test needs the marker femm")

    for handler in HANDLERS.values():
        monkeypatch.setattr(handler, "openfemm", openfemm)
