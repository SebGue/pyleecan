"""Configuration and folder of the user.

- The library (machines, materials: ``DATA_DIR``; colors: ``plot``; style of the GUI: ``RES_PATH``) is
  read in the package and never written.
- ``USER_DIR`` only holds the files of the user: ``machines``, ``materials``, the
  configuration (``config.json``, the values differing from the default ones) and the log.
  Nothing is created by an import: ``init_user_dir`` (GUI) and ``save_config_dict`` do.
- v1 used the same folder and erased its sub-folders ``Machine`` and ``Material`` when its
  version changed. v2 has its own sub-folders and configuration file, copies the files of
  the user from the v1 ones once, and never writes nor deletes a v1 file.
"""

from copy import deepcopy
from hashlib import sha256
from importlib.resources import files
from json import JSONDecodeError, dumps, load, loads
from logging import getLogger
from os import fdopen, makedirs, remove, replace, walk
from os.path import basename, dirname, isdir, isfile, join, normcase, realpath, relpath
from shutil import copyfile
from tempfile import mkstemp
from time import sleep

from matplotlib import colormaps, font_manager
from matplotlib.colors import ListedColormap
from numpy import load as np_load

from pyleecan.default_config_dict import default_config_dict
from pyleecan.loggers import GUI_LOG_NAME

REPLACE_ATTEMPTS = 20
REPLACE_DELAY = 0.05  # [s] between two attempts to replace the config file

USER_FOLDERS = {"machines": "Machine", "materials": "Material"}
"""{folder of the user: folder of v1}"""

V1_CONF_NAME = "main_config_dict.json"
"""Configuration file of v1: read when there is none of v2, never written"""


def _definitions():
    """Module of the paths (imports this one)."""
    from pyleecan import definitions

    return definitions


# --- Configuration


def default_config() -> dict:
    """Configuration without user values."""
    module = _definitions()
    config = deepcopy(default_config_dict)
    config["MAIN"]["MACHINE_DIR"] = join(module.USER_DIR, "machines").replace("\\", "/")
    config["MAIN"]["MATLIB_DIR"] = join(module.USER_DIR, "materials").replace("\\", "/")
    config["GUI"]["CSS_PATH"] = _find_file(
        ("GUI", "gui"), config["GUI"]["CSS_NAME"], join(module.RES_PATH, "pyleecan.css")
    )
    config["PLOT"]["FONT_NAME"] = module.DEFAULT_FONT
    return config


def save_config_dict(config_dict: dict) -> None:
    """Save the values differing from the default ones in the file of the user

    Parameters
    ----------
    config_dict : dict
        new values to put in the config file
    """
    path = _definitions().CONF_PATH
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
            value = _changed_values(value, default[key])
            if value:
                values[key] = value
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
    user_dir = _definitions().USER_DIR
    values = _read_config(join(user_dir, V1_CONF_NAME))
    values.pop("version", None)
    values.get("PLOT", {}).pop("COLOR_DICT", None)
    # Paths of v1 in USER_DIR, written in its file: not a choice of the user
    for group in values.values():
        if isinstance(group, dict):
            for key, value in list(group.items()):
                if key.endswith(("_DIR", "_PATH")) and _is_in(value, user_dir):
                    del group[key]
    return values


def get_config_dict() -> dict:
    """Return the config dict (default values, updated by the ones of the user)

    Returns
    -------
    config_dict: dict
        dictionary gather the parameters of the software
    """
    module = _definitions()
    logger = getLogger(GUI_LOG_NAME)
    default = default_config()
    config_dict = deepcopy(default)
    if isfile(module.CONF_PATH):
        update_dict(source=config_dict, update=_read_config(module.CONF_PATH))
    else:
        update_dict(source=config_dict, update=_v1_config())

    for key in ("MACHINE_DIR", "MATLIB_DIR"):
        if not isdir(config_dict["MAIN"][key]):
            config_dict["MAIN"][key] = default["MAIN"][key]
    if not isfile(config_dict["GUI"]["CSS_PATH"]):
        config_dict["GUI"]["CSS_PATH"] = default["GUI"]["CSS_PATH"]

    # Colors of the library, then of the user
    with open(
        join(module.MAIN_DIR, "plot", "pyleecan_color.json"), "r", encoding="utf-8"
    ) as color_file:
        config_dict["PLOT"]["COLOR_DICT"] = load(color_file)
    color_path = _find_file(("Plot", "plot"), config_dict["PLOT"]["COLOR_DICT_NAME"])
    if color_path:
        update_dict(
            source=config_dict["PLOT"]["COLOR_DICT"], update=_read_config(color_path)
        )

    _register_colormap(config_dict["PLOT"]["COLOR_DICT"], module.DEFAULT_COLOR_MAP)

    # Check if font is available
    font_name = config_dict["PLOT"]["FONT_NAME"]
    if font_name not in [f.name for f in font_manager.fontManager.ttflist]:
        logger.warning(
            "WARNING: %s font not available. Try: matplotlib.font_manager._rebuild()",
            font_name,
        )
        config_dict["PLOT"]["FONT_NAME"] = module.DEFAULT_FONT

    return config_dict


def _register_colormap(color_dict, default):
    """Register the colormap of the user (.npy file), if it is not a matplotlib one."""
    name = color_dict["COLOR_MAP"]
    try:
        colormaps.get_cmap(name)
        return
    except ValueError:
        pass
    path = "" if "." in name else _find_file(("Plot", "plot"), name + ".npy")
    if path:
        colormaps.register(cmap=ListedColormap(np_load(path)), name=name)
    else:
        color_dict["COLOR_MAP"] = default


def _find_file(folders, name, library=""):
    """Path of a file of the user, else of the library ("" if there is none)."""
    module = _definitions()
    for folder in folders:
        path = join(module.USER_DIR, folder, name)
        if isfile(path):
            return path.replace("\\", "/")
    return library.replace("\\", "/")


def update_dict(source, update):
    for key, value in update.items():
        if isinstance(value, dict):
            source[key] = update_dict(source.get(key, {}), value)
        else:
            source[key] = value
    return source


# --- Folder of the user


def _is_in(path, folder):
    """True if a path is in a folder (or is the folder)."""
    path, folder = normcase(realpath(str(path))), normcase(realpath(str(folder)))
    return path == folder or path.startswith(join(folder, ""))


def is_library_file(path) -> bool:
    """True for a file of the library (in the package: not to be written)

    Parameters
    ----------
    path : str
        Path of a file or of a folder
    """
    return bool(path) and _is_in(path, _definitions().DATA_DIR)


def init_user_dir() -> None:
    """Create the folders of the user, with their files of v1 (copied once)"""
    user_dir = _definitions().USER_DIR
    for name, v1_name in USER_FOLDERS.items():
        folder = join(user_dir, name)
        if isdir(folder):
            continue
        makedirs(folder)
        v1_folder = join(user_dir, v1_name)
        if isdir(v1_folder):
            copied = copy_user_files(v1_folder, folder)
            getLogger(GUI_LOG_NAME).info(
                "%d files of pyleecan v1 copied from %s to %s",
                copied,
                v1_folder,
                folder,
            )


def copy_user_files(v1_folder, folder) -> int:
    """Copy the files of a v1 folder, except the ones of the v1 library

    Parameters
    ----------
    v1_folder : str
        Folder of v1: copies of the library and files of the user
    folder : str
        Folder to fill

    Returns
    -------
    count : int
        Number of files copied
    """
    library = _v1_library()
    count = 0
    for path, _, names in walk(v1_folder):
        for name in names:
            source = join(path, name)
            if _digest(source) in library.get(basename(name), ()):
                continue
            target = join(folder, relpath(source, v1_folder))
            makedirs(dirname(target), exist_ok=True)
            copyfile(source, target)
            count += 1
    return count


def _v1_library():
    """{file name: digests of its contents in the versions of v1}"""
    path = files("pyleecan.utils").joinpath("v1_library.json")
    return loads(path.read_text(encoding="utf-8"))


def _digest(path):
    """Digest of a file, whatever its line endings."""
    with open(path, "rb") as file:
        return sha256(file.read().replace(b"\r\n", b"\n")).hexdigest()[:20]
