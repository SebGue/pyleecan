from __future__ import annotations

from pydantic import Field

from pyleecan._core.legacy_model import LegacyModel
from pyleecan.gui_option.unit import Unit


class GUIOption(LegacyModel):
    """GUIOption

    Attributes
    ----------
    unit : Unit or None
        Unit options
        Default: Unit()
    """

    unit: Unit = Field(default_factory=lambda: Unit())
    """Unit options"""
