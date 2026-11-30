"""Shared configuration of the tests."""

import os
import shutil
from pathlib import Path

def pytest_sessionstart(session):
    """Start the GUI, save and load tests on empty result folders.

    The GUI tests check that their output files do not exist yet
    (``assert not isfile(...)``, ``makedirs``): the files left by a run
    stopped midway made the next run fail. Only ``Results/GUI`` and ``Results/Save_Load`` are emptied
    (the legacy tests empty the whole Tests/Results folder at import); under
    pytest-xdist, only by the controller.
    """
    if os.environ.get("PYTEST_XDIST_WORKER"):
        return
    clear_gui_results()
    # As the GUI tests: the save and load tests expect an empty folder
    from tests._test_paths import save_load_path

    clear_gui_results(save_load_path)


def clear_gui_results(path=None):
    """Empty the result folder of the GUI tests (save_gui_path)."""
    from tests._test_paths import save_gui_path

    path = Path(path or save_gui_path)
    if path.is_dir():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)
