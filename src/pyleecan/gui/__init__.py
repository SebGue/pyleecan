import sys

from matplotlib import use

from pyleecan._core.optional_module import check_module

check_module("PySide6", "gui")
from pyleecan.definitions import config_dict
from pyleecan.gui.utils.units import GUIOption

# Set Matplotlib backend ONLY if pyplot was not loaded since it cannot be changed savely
if "matplotlib.pyplot" not in sys.modules:
    use("qtagg")  # Use PySide6 backend

gui_option = GUIOption()
"""Options of the GUI (units)"""
gui_option.unit.unit_m = config_dict["GUI"]["UNIT_M"]  # Use mm
gui_option.unit.unit_m2 = config_dict["GUI"]["UNIT_M2"]  # Use mm²
