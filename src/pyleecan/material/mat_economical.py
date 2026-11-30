# Experimental pydantic model generated from Generator/ClassesRef/Material/MatEconomical.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan._core.legacy_model import LegacyModel


class MatEconomical(LegacyModel):
    """material ecomomical properties

    Attributes
    ----------
    cost_unit : float or None
        Cost of one kilo of material
        Unit: unit/kg; Default: 0.127; Minimum: 0
    unit_name : str or None
        Name of the unit
        Default: "$"
    """

    cost_unit: float | None = Field(
        default=0.127, ge=0, json_schema_extra={"unit": "unit/kg"}
    )
    """Cost of one kilo of material"""
    unit_name: str | None = "$"
    """Name of the unit"""

    _package: ClassVar[str] = "Material"
    """Name of the package of the legacy class module"""
