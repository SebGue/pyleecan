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
from pyleecan._core.config.style import options_2d, options_3d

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
    "dict_2D",
    "dict_3D",
]

config_dict = get_config_dict()
"""Default values, and those of the user (if any)"""
dict_2D = options_2d(config_dict)
"""Options of the 2D plots of the data (``plot_2D_Data(..., **dict_2D)``)"""
dict_3D = options_3d(config_dict)
"""Options of the 3D plots of the data"""
