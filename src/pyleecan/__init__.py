"""Pyleecan, Python Library for Electrical Engineering Computational Analysis.

Design and simulation of electrical machines. The classes are imported from their package
(``from pyleecan.slot import SlotW11``); here: ``load``, ``load_machine``, ``load_material``, ``library_path``,
the folder of the user (``USER_DIR``), the command line (``main``) and the version (``__version__``).
"""

import sys
from typing import TYPE_CHECKING

from pyleecan._core.config.loggers import init_default_log
from pyleecan._core.config.paths import USER_DIR
from pyleecan._core.v1_imports import install

if TYPE_CHECKING:
    from pyleecan._core.io.load import library_path, load, load_machine, load_material

__all__ = ["USER_DIR", "library_path", "load", "load_machine", "load_material", "main"]

if TYPE_CHECKING:
    __version__: str
    """Version of the installed package (the one of pyproject.toml), read on first access"""

init_default_log()
install()  # Errors of the v1 imports
if "marimo" in sys.modules:
    # In a marimo notebook: the figures in its interactive viewer
    from pyleecan.scidatatool.plot.figure import set_marimo_interactive

    set_marimo_interactive()


def __getattr__(name):
    """Public names given on first access: ``from pyleecan import load``, ``__version__``."""
    if name == "__version__":
        # Imported here: importlib.metadata only loaded when the version is read
        from importlib.metadata import version

        globals()[name] = value = version("pyleecan")  # Read once
        return value
    if name in ("load", "load_machine", "load_material", "library_path"):
        from pyleecan._core.io import load as module

        return getattr(module, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main():
    """Start the GUI (command ``pyleecan``), or ``pyleecan workspace``: the VS Code workspace of a folder."""
    from sys import argv

    if argv[1:2] == ["workspace"]:
        # Imported here: the command does not load the GUI, nor the GUI this module
        from pyleecan._core.config.vscode_workspace import main as workspace_main

        raise SystemExit(workspace_main(argv[2:]))
    # Imported here: PySide6 only loaded for the GUI, not by "import pyleecan"
    from pyleecan.gui.run_gui import run_GUI

    run_GUI(argv)
