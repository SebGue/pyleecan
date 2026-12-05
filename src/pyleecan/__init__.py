from pyleecan._core.config.loggers import init_default_log
from pyleecan._core.config.paths import PACKAGE_NAME as PACKAGE_NAME
from pyleecan._core.config.paths import USER_DIR as USER_DIR
from pyleecan._core.v1_imports import install

__version__ = "2.0.0a1"

init_default_log()
install()  # Errors of the v1 imports


def __getattr__(name):
    """Public names given on first access: ``from pyleecan import load``."""
    if name in ("load", "load_machine", "load_material", "library_path"):
        from pyleecan._core.io import load as module

        return getattr(module, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main():
    """Start the GUI (command ``pyleecan``)."""
    from sys import argv

    from pyleecan.gui.run_gui import run_GUI

    run_GUI(argv)
