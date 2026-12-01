"""``python -m pyleecan``: start the GUI."""

from sys import argv

from pyleecan.gui.run_gui import run_GUI

if __name__ == "__main__":
    run_GUI(argv)
