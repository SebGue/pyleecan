"""Folders and configuration of pyleecan (``from pyleecan.definitions import DATA_DIR``)."""

from pyleecan._core.config.config import DEFAULT_COLOR_MAP, get_config_dict
from pyleecan._core.config.paths import (
    CONF_PATH,
    DATA_DIR,
    MAIN_DIR,
    PACKAGE_NAME,
    RES_PATH,
    RESULT_DIR,
    USER_DIR,
)

__all__ = [
    "CONF_PATH",
    "DATA_DIR",
    "DEFAULT_COLOR_MAP",
    "MAIN_DIR",
    "PACKAGE_NAME",
    "RESULT_DIR",
    "RES_PATH",
    "USER_DIR",
    "config_dict",
]

config_dict = get_config_dict()
"""Default values, and those of the user (if any)"""
