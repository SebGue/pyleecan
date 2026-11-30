# Experimental pydantic model generated from Generator/ClassesRef/GUI_Option/GUIOption.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan.Classes_pydantic._legacy_model import LegacyModel
from pyleecan.Classes_pydantic.gui_option.unit import Unit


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

    _package: ClassVar[str] = "GUIOption"
    """Name of the package of the legacy class module"""
