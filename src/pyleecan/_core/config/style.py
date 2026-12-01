"""Options of the plots of the data, from the configuration.

The colors are the ones of ``pyleecan_color.json``, replaced by those of the user
(``plot/pyleecan_color.json`` in the folder of the user).
"""


def options_2d(config_dict: dict) -> dict:
    """Options of the 2D plots (``pyleecan.definitions.dict_2D``)."""
    plot = config_dict["PLOT"]
    return {"color_list": plot["COLOR_DICT"]["COLOR_LIST"], **_fonts(plot)}


def options_3d(config_dict: dict) -> dict:
    """Options of the 3D plots (``pyleecan.definitions.dict_3D``)."""
    plot = config_dict["PLOT"]
    return {"colormap": plot["COLOR_DICT"]["COLOR_MAP"], **_fonts(plot)}


def _fonts(plot):
    return {
        "font_name": plot["FONT_NAME"],
        "font_size_title": plot["FONT_SIZE_TITLE"],
        "font_size_label": plot["FONT_SIZE_LABEL"],
        "font_size_legend": plot["FONT_SIZE_LEGEND"],
    }
