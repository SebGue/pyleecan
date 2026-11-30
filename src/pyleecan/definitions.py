from os.path import abspath, dirname, join, normpath, realpath

from matplotlib import font_manager

from pyleecan import PACKAGE_NAME, USER_DIR
from pyleecan.utils.init_environment import get_config_dict

PYTHON_DEFAULT_ENCODING = "utf-8-sig"

MAIN_DIR = dirname(realpath(__file__)).replace("\\", "/")
ROOT_DIR = normpath(abspath(join(MAIN_DIR, "..", ".."))).replace("\\", "/")

DATA_DIR = join(MAIN_DIR, "data").replace("\\", "/")
RESULT_DIR = join(MAIN_DIR, "Results").replace("\\", "/")

GUI_DIR = join(MAIN_DIR, "gui").replace("\\", "/")
RES_PATH = join(GUI_DIR, "resources").replace("\\", "/")  # Default Resouces folder name
RES_NAME = "pyleecan.qrc"  # Default Resouces file name

TEST_DIR = join(ROOT_DIR, "tests").replace("\\", "/")

CONF_PATH = join(USER_DIR, "main_config_dict.json")

# Matplotlib definitions
# Get a "sans-serif" font as default (works for Linux and Windows)
DEFAULT_FONT = font_manager.FontProperties(family=["sans-serif"]).get_name()
DEFAULT_COLOR_MAP = "RdBu_r"

# Load the config file (create one if it doesn't exist)
config_dict = get_config_dict()
