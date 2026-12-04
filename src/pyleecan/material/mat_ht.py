from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatHT(PyleecanModel):
    """Material Heat Transfer properties"""

    lambda_x: float | None = Field(default=1, ge=0, json_schema_extra={"unit": "W/K"})
    """thermal conductivity (XY is lamination plane, Z is rotation axis)"""
    lambda_y: float | None = Field(default=1, ge=0, json_schema_extra={"unit": "W/K"})
    """thermal conductivity (XY is lamination plane, Z is rotation axis)"""
    lambda_z: float | None = Field(default=1, ge=0, json_schema_extra={"unit": "W/K"})
    """thermal conductivity (XY is lamination plane, Z is rotation axis)"""
    Cp: float | None = Field(default=1, ge=0, json_schema_extra={"unit": "W/kg/K"})
    """specific heat capacity"""
    alpha: float | None = Field(default=0, ge=0)
    """thermal expansion coefficient"""
