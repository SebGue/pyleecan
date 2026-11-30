"""Shared configuration of the tests."""

import atexit
import logging
import os
import shutil
import tempfile
from pathlib import Path

# Before any import of pyleecan, matplotlib or Qt: no window, and the folder of the user
# (configuration, log, machines, results) is a temporary one
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
USER_DIR = tempfile.mkdtemp(prefix="pyleecan_tests_")
os.environ["PYLEECAN_USER_DIR"] = USER_DIR


def pytest_sessionstart(session):
    """Start the GUI, save and load tests on empty result folders.

    The GUI tests check that their output files do not exist yet
    (``assert not isfile(...)``, ``makedirs``): the files left by a run
    stopped midway made the next run fail. Only ``Results/GUI`` and ``Results/Save_Load`` are
    emptied; under pytest-xdist, only by the controller.
    """
    if os.environ.get("PYTEST_XDIST_WORKER"):
        return
    from tests._test_paths import save_gui_path, save_load_path

    for folder in (save_gui_path, save_load_path):
        path = Path(folder)
        if path.is_dir():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)


@atexit.register
def remove_user_dir():
    logging.shutdown()  # Log file
    shutil.rmtree(USER_DIR, ignore_errors=True)
