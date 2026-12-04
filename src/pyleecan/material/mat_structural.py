from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatStructural(PyleecanModel):
    """Material Structural properties"""

    rho: float | None = Field(default=7650, ge=0, json_schema_extra={"unit": "kg/m^3"})
    """mass per unit volume [kg/m3]"""
    Ex: float | None = Field(
        default=215000000000.0, ge=0, json_schema_extra={"unit": "Pa"}
    )
    """equivalent Young modulus (XY is lamination plane, Z is rotation axis)"""
    Ey: float | None = Field(
        default=215000000000.0, ge=0, json_schema_extra={"unit": "Pa"}
    )
    """equivalent Young modulus (XY is lamination plane, Z is rotation axis)"""
    Ez: float | None = Field(
        default=80000000000, ge=0, json_schema_extra={"unit": "Pa"}
    )
    """equivalent Young modulus (XY is lamination plane, Z is rotation axis)"""
    nu_xy: float | None = Field(default=0.3, ge=0)
    """equivalent Poisson ratio in the XY plane (XY is lamination plane, Z is rotation axis)"""
    nu_xz: float | None = Field(default=0.03, ge=0)
    """equivalent Poisson ratio in the XZ plane (XY is lamination plane, Z is rotation axis)"""
    nu_yz: float | None = Field(default=0.03, ge=0)
    """equivalent Poisson ratio in the YZ plane (XY is lamination plane, Z is rotation axis)"""
    Gxz: float | None = Field(
        default=2000000000, ge=0, json_schema_extra={"unit": "Pa"}
    )
    """shear modulus in XY plane (XY is lamination plane, Z is rotation axis)"""
    Gxy: float | None = Field(default=0, ge=0, json_schema_extra={"unit": "Pa"})
    """shear modulus in XZ plane (XY is lamination plane, Z is rotation axis)"""
    Gyz: float | None = Field(
        default=2000000000, ge=0, json_schema_extra={"unit": "Pa"}
    )
    """shear modulus in YZ plane (XY is lamination plane, Z is rotation axis)"""
