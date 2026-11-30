import os
import platform

from pyleecan._core.v1_imports import install
from pyleecan.loggers import init_default_log

PACKAGE_NAME = "pyleecan"
# User folder (to store machine/materials/config)
if platform.system() == "Windows":
    USER_DIR = os.path.join(os.environ["APPDATA"], PACKAGE_NAME)
    USER_DIR = USER_DIR.replace("\\", "/")
else:
    USER_DIR = os.environ["HOME"] + "/.local/share/" + PACKAGE_NAME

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
