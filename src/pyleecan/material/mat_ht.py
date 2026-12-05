"""Material Heat Transfer properties."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatHT(PyleecanModel):
    """Material Heat Transfer properties.

    Attributes
    ----------
    lambda_x : float or None, default 1, minimum 0
        Thermal conductivity (XY is lamination plane, Z is rotation axis) [W/K]
    lambda_y : float or None, default 1, minimum 0
        Thermal conductivity (XY is lamination plane, Z is rotation axis) [W/K]
    lambda_z : float or None, default 1, minimum 0
        Thermal conductivity (XY is lamination plane, Z is rotation axis) [W/K]
    Cp : float or None, default 1, minimum 0
        Specific heat capacity [W/kg/K]
    alpha : float or None, default 0, minimum 0
        Thermal expansion coefficient
    """

    lambda_x: float | None = Field(default=1, ge=0)
    """Thermal conductivity (XY is lamination plane, Z is rotation axis) [W/K]"""
    lambda_y: float | None = Field(default=1, ge=0)
    """Thermal conductivity (XY is lamination plane, Z is rotation axis) [W/K]"""
    lambda_z: float | None = Field(default=1, ge=0)
    """Thermal conductivity (XY is lamination plane, Z is rotation axis) [W/K]"""
    Cp: float | None = Field(default=1, ge=0)
    """Specific heat capacity [W/kg/K]"""
    alpha: float | None = Field(default=0, ge=0)
    """Thermal expansion coefficient"""
