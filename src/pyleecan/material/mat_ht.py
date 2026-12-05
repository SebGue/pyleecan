"""Material Heat Transfer properties."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatHT(PyleecanModel):
    """Material Heat Transfer properties

    Attributes
    ----------
    lambda_x : float or None, unit W/K, default 1, minimum 0
        thermal conductivity (XY is lamination plane, Z is rotation axis)
    lambda_y : float or None, unit W/K, default 1, minimum 0
        thermal conductivity (XY is lamination plane, Z is rotation axis)
    lambda_z : float or None, unit W/K, default 1, minimum 0
        thermal conductivity (XY is lamination plane, Z is rotation axis)
    Cp : float or None, unit W/kg/K, default 1, minimum 0
        specific heat capacity
    alpha : float or None, default 0, minimum 0
        thermal expansion coefficient
    """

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
