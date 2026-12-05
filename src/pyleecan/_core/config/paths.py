"""Folders of the package and of the user."""

import os
import sys
from os.path import dirname, join, realpath
from pathlib import Path

PACKAGE_NAME: str = "pyleecan"
"""Name of the package (folder of the user, resources)"""


def _user_dir() -> str:
    if os.environ.get("PYLEECAN_USER_DIR"):
        return Path(os.environ["PYLEECAN_USER_DIR"]).as_posix()
    home = Path.home()
    if sys.platform == "win32":
        appdata = os.environ.get("APPDATA")
        folder = Path(appdata) if appdata else home / "AppData" / "Roaming"
    else:
        folder = home / ".local" / "share"
        if sys.platform == "darwin" and not (folder / PACKAGE_NAME).is_dir():
            folder = home / "Library" / "Application Support"  # v1: ~/.local/share
    return (folder / PACKAGE_NAME).as_posix()


USER_DIR: str = _user_dir()
"""Folder of the user (machines, materials, configuration, log)"""
CONF_PATH: str = join(USER_DIR, "config.json")
"""Configuration of the user"""
RESULT_DIR: str = join(USER_DIR, "results").replace("\\", "/")
"""Default result folder"""

MAIN_DIR: str = dirname(dirname(dirname(realpath(__file__)))).replace("\\", "/")
"""Folder of the package"""
DATA_DIR: str = join(MAIN_DIR, "library").replace("\\", "/")
"""Library of pyleecan (folders machine, material), read only; name of v1, used in files"""
RES_PATH: str = join(MAIN_DIR, "gui", "resources").replace("\\", "/")
"""Resources of the GUI"""
