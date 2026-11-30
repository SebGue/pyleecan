from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.gui_option.unit import Unit


class GUIOption(PyleecanModel):
    """GUIOption

    Attributes
    ----------
    unit : Unit or None
        Unit options
        Default: Unit()
    """

    unit: Unit = Field(default_factory=lambda: Unit())
    """Unit options"""
