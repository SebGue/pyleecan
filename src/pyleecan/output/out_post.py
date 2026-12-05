"""Gather the parameters for the post-processings."""

from __future__ import annotations

from pyleecan._core.pyleecan_model import PyleecanModel


class OutPost(PyleecanModel):
    """Gather the parameters for the post-processings

    Attributes
    ----------
    legend_name : str
        Name to use in the legend in case of comparison
        Default: ""
    line_color : str
        Color to use in case of comparison
        Default: ""
    """

    legend_name: str = ""
    """Name to use in the legend in case of comparison"""
    line_color: str = ""
    """Color to use in case of comparison"""
