"""Start of the GUI, in its own process (one QApplication per process)."""

import subprocess
import sys


def test_run_gui():
    code = """
from PySide6.QtWidgets import QApplication

from pyleecan.gui.run_gui import run_GUI


def check(self=None):
    windows = [w for w in QApplication.topLevelWidgets() if w.isVisible()]
    assert [type(w).__name__ for w in windows] == ["SidebarWindow"], windows
    return 3


QApplication.exec = check
run_GUI(["pyleecan"])
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    assert result.returncode == 3, result.stderr
