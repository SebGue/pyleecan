import os
import platform
from pathlib import Path

from pyleecan._core.v1_imports import install
from pyleecan.loggers import init_default_log

PACKAGE_NAME = "pyleecan"
# User folder (to store machine/materials/config)


def _user_dir():
    if os.environ.get("PYLEECAN_USER_DIR"):
        return Path(os.environ["PYLEECAN_USER_DIR"]).as_posix()
    home = Path.home()
    if platform.system() == "Windows":
        appdata = os.environ.get("APPDATA")
        folder = Path(appdata) if appdata else home / "AppData" / "Roaming"
    else:
        folder = home / ".local" / "share"
        if platform.system() == "Darwin" and not (folder / PACKAGE_NAME).is_dir():
            folder = home / "Library" / "Application Support"  # v1: ~/.local/share
    return (folder / PACKAGE_NAME).as_posix()


USER_DIR = _user_dir()

__version__ = "1.5.2"

init_default_log()
install()  # Errors of the v1 imports


def __getattr__(name):
    """Public names given on first access: ``from pyleecan import load``."""
    if name == "load":
        from pyleecan._core.io.load import load

        return load
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main():
    from sys import argv

    from pyleecan.run_gui import run_GUI

    run_GUI(argv)
