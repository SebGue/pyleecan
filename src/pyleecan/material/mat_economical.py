"""Material ecomomical properties."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatEconomical(PyleecanModel):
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
