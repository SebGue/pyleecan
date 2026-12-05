"""Material ecomomical properties."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatEconomical(PyleecanModel):
    """material ecomomical properties

    Attributes
    ----------
    cost_unit : float or None, unit unit/kg, default 0.127, minimum 0
        Cost of one kilo of material
    unit_name : str or None, default "$"
        Name of the unit
    """

    cost_unit: float | None = Field(
        default=0.127, ge=0, json_schema_extra={"unit": "unit/kg"}
    )
    """Cost of one kilo of material"""
    unit_name: str | None = "$"
    """Name of the unit"""
