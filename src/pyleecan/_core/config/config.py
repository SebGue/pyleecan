"""Values of the configuration: default ones, replaced by those of the user.

- The package is read only: library (``DATA_DIR``), colors (``COLOR_PATH``), style of the
  GUI (``RES_PATH``).
- The file of the user (``CONF_PATH``) holds the values which differ from the default ones. An
  import writes nothing: ``save_config_dict`` does.
"""

from copy import deepcopy
from json import JSONDecodeError, dumps, load
from logging import getLogger
from os import fdopen, makedirs, remove, replace
from os.path import dirname, isdir, isfile, join
from tempfile import mkstemp
from time import sleep

from numpy import load as np_load

from pyleecan._core.config import paths
from pyleecan._core.config.loggers import GUI_LOG_NAME
from pyleecan._core.config.user_files import is_in

REPLACE_ATTEMPTS = 20
"""Attempts to replace the configuration file when another process has it open (Windows)"""
REPLACE_DELAY = 0.05
"""Delay between two attempts to replace the configuration file [s]"""

DEFAULT_COLOR_MAP = "RdBu_r"
"""Colormap of matplotlib used when the color set has none or its file is missing"""

DEFAULT_CONFIG: dict[str, dict] = {
    "MAIN": {
        "MACHINE_DIR": "",
        "MATLIB_DIR": "",
        "RESULT_DIR": "",  # GUI
        "FEMM_VERSION": "",  # "4.2", "5.0", or the installed one
    },
    "GUI": {
        "UNIT_M": 1,  # length unit: 0 for m, 1 for mm
        "UNIT_M2": 1,  # Surface unit: 0 for m^2, 1 for mm^2
        "CSS_NAME": "pyleecan.css",
        "CSS_PATH": "",
    },
    "PLOT": {
        "COLOR_DICT_NAME": "pyleecan_color.json",  # Name of the color set to use
        "COLOR_DICT": {},
        "FONT_NAME": "sans-serif",  # Font of matplotlib available on every system
        "FONT_FAMILY_PYVISTA": "courier",
        "FONT_SIZE_TITLE": 12,
        "FONT_SIZE_LABEL": 10,
        "FONT_SIZE_LEGEND": 8,
    },
}
"""Default values"""

COLOR_PATH = join(dirname(__file__), "pyleecan_color.json")
"""Colors of the library"""

GUI_FOLDERS = ("gui", "GUI")
"""Folders of the user with the style sheet of the GUI: the one of v2, then the one of v1"""
PLOT_FOLDERS = ("plot", "Plot")
"""Folders of the user with the colors of the plots: the one of v2, then the one of v1"""
V1_CONF_NAME = "main_config_dict.json"
"""Configuration file of v1: read when there is none of v2, never written"""


def default_config() -> dict:
    """Configuration without user values."""
    config = deepcopy(DEFAULT_CONFIG)
    config["MAIN"]["MACHINE_DIR"] = join(paths.USER_DIR, "machines").replace("\\", "/")
    config["MAIN"]["MATLIB_DIR"] = join(paths.USER_DIR, "materials").replace("\\", "/")
    config["GUI"]["CSS_PATH"] = _find_file(
        GUI_FOLDERS, config["GUI"]["CSS_NAME"], join(paths.RES_PATH, "pyleecan.css")
    )
    return config


def save_config_dict(config_dict: dict) -> None:
    """Save the values differing from the default ones in the file of the user.

    Parameters
    ----------
    config_dict : dict
        new values to put in the config file
    """
    path = paths.CONF_PATH
    config_dict = deepcopy(config_dict)
    config_dict.get("PLOT", {}).pop("COLOR_DICT", None)  # Read from the color files
    values = _changed_values(config_dict, default_config())
    _keep_missing_folders(values, _read_config(path))
    content = dumps(values, sort_keys=True, indent=4, separators=(",", ": "))
    # The file is written only when its content changes, and atomically (temporary file
    # then replace): another process never reads a truncated file
    if isfile(path):
        with open(path, "r", encoding="utf-8") as config_file:
            if config_file.read() == content:
                return
    makedirs(dirname(path), exist_ok=True)
    descriptor, temp_path = mkstemp(prefix="config_", suffix=".tmp", dir=dirname(path))
    try:
        with fdopen(descriptor, "w", encoding="utf-8", newline="\n") as config_file:
            config_file.write(content)
        for attempt in range(REPLACE_ATTEMPTS):
            try:
                replace(temp_path, path)
                break
            except PermissionError:  # Windows: file open in another process
                if attempt == REPLACE_ATTEMPTS - 1:
                    raise
                sleep(REPLACE_DELAY)
    finally:
        if isfile(temp_path):
            remove(temp_path)


def _changed_values(config, default):
    """Values of config which differ from the default ones."""
    values = {}
    for key, value in config.items():
        if isinstance(value, dict) and isinstance(default.get(key), dict):
            changed = _changed_values(value, default[key])
            if changed:
                values[key] = changed
        elif key not in default or value != default[key]:
            values[key] = value
    return values


def _keep_missing_folders(values, saved):
    """Keep the folders which are not available now (the default is used meanwhile)."""
    for key in ("MACHINE_DIR", "MATLIB_DIR"):
        folder = saved.get("MAIN", {}).get(key)
        if folder and not isdir(folder) and key not in values.get("MAIN", {}):
            values.setdefault("MAIN", {})[key] = folder


def _read_config(path):
    """Content of a config file ({} if it is missing or not readable)."""
    try:
        with open(path, "r", encoding="utf-8") as config_file:
            values = load(config_file)
    except FileNotFoundError:
        return {}
    except (OSError, JSONDecodeError, UnicodeDecodeError) as error:
        getLogger(GUI_LOG_NAME).warning("Configuration %s not read: %s", path, error)
        return {}
    return values if isinstance(values, dict) else {}


def _v1_config():
    """Values of the user in the configuration of v1."""
    user_dir = paths.USER_DIR
    values = _read_config(join(user_dir, V1_CONF_NAME))
    values.pop("version", None)
    values.get("PLOT", {}).pop("COLOR_DICT", None)
    # Paths of v1 in USER_DIR, written in its file: not a choice of the user
    for group in values.values():
        if isinstance(group, dict):
            for key, value in list(group.items()):
                if key.endswith(("_DIR", "_PATH")) and is_in(value, user_dir):
                    del group[key]
    return values


def get_config_dict() -> dict:
    """Return the config dict (default values, updated by the ones of the user).

    Returns
    -------
    config_dict: dict
        dictionary gather the parameters of the software
    """
    default = default_config()
    config_dict = deepcopy(default)
    if isfile(paths.CONF_PATH):
        update_dict(source=config_dict, update=_read_config(paths.CONF_PATH))
    else:
        update_dict(source=config_dict, update=_v1_config())

    for key in ("MACHINE_DIR", "MATLIB_DIR"):
        if not isdir(config_dict["MAIN"][key]):
            config_dict["MAIN"][key] = default["MAIN"][key]
    if not isfile(config_dict["GUI"]["CSS_PATH"]):
        config_dict["GUI"]["CSS_PATH"] = default["GUI"]["CSS_PATH"]

    # Colors of the library, then of the user
    with open(COLOR_PATH, "r", encoding="utf-8") as color_file:
        config_dict["PLOT"]["COLOR_DICT"] = load(color_file)
    color_path = _find_file(PLOT_FOLDERS, config_dict["PLOT"]["COLOR_DICT_NAME"])
    if color_path:
        update_dict(
            source=config_dict["PLOT"]["COLOR_DICT"], update=_read_config(color_path)
        )

    _register_colormap(config_dict["PLOT"]["COLOR_DICT"])

    return config_dict


def _register_colormap(color_dict):
    """Register the colormap of the user (.npy file), if it is not a matplotlib one."""
    name = color_dict["COLOR_MAP"]
    if not name:
        color_dict["COLOR_MAP"] = DEFAULT_COLOR_MAP
        return
    # Local import: heavy, only for a colormap chosen by the user
    from matplotlib import colormaps
    from matplotlib.colors import ListedColormap

    try:
        colormaps.get_cmap(name)
        return
    except ValueError:
        pass
    path = "" if "." in name else _find_file(PLOT_FOLDERS, name + ".npy")
    if path:
        colormaps.register(cmap=ListedColormap(np_load(path)), name=name)
    else:
        color_dict["COLOR_MAP"] = DEFAULT_COLOR_MAP


def _find_file(folders, name, library=""):
    """Path of a file of the user, else of the library ("" if there is none)."""
    for folder in folders:
        path = join(paths.USER_DIR, folder, name)
        if isfile(path):
            return path.replace("\\", "/")
    return library.replace("\\", "/")


def update_dict(source, update):
    """Update a dict with the values of another one, level by level."""
    for key, value in update.items():
        if isinstance(value, dict):
            source[key] = update_dict(source.get(key, {}), value)
        else:
            source[key] = value
    return source
