"""Material Structural properties."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class MatStructural(PyleecanModel):
    """Material Structural properties.

    Attributes
    ----------
    rho : float or None, default 7650, minimum 0
        Mass per unit volume [kg/m^3]
    Ex : float or None, default 215000000000.0, minimum 0
        Equivalent Young modulus (XY is lamination plane, Z is rotation axis) [Pa]
    Ey : float or None, default 215000000000.0, minimum 0
        Equivalent Young modulus (XY is lamination plane, Z is rotation axis) [Pa]
    Ez : float or None, default 80000000000, minimum 0
        Equivalent Young modulus (XY is lamination plane, Z is rotation axis) [Pa]
    nu_xy : float or None, default 0.3, minimum 0
        Equivalent Poisson ratio in the XY plane (XY is lamination plane, Z is rotation axis)
    nu_xz : float or None, default 0.03, minimum 0
        Equivalent Poisson ratio in the XZ plane (XY is lamination plane, Z is rotation axis)
    nu_yz : float or None, default 0.03, minimum 0
        Equivalent Poisson ratio in the YZ plane (XY is lamination plane, Z is rotation axis)
    Gxz : float or None, default 2000000000, minimum 0
        Shear modulus in XY plane (XY is lamination plane, Z is rotation axis) [Pa]
    Gxy : float or None, default 0, minimum 0
        Shear modulus in XZ plane (XY is lamination plane, Z is rotation axis) [Pa]
    Gyz : float or None, default 2000000000, minimum 0
        Shear modulus in YZ plane (XY is lamination plane, Z is rotation axis) [Pa]
    """

    rho: float | None = Field(default=7650, ge=0)
    """Mass per unit volume [kg/m^3]"""
    Ex: float | None = Field(default=215000000000.0, ge=0)
    """Equivalent Young modulus (XY is lamination plane, Z is rotation axis) [Pa]"""
    Ey: float | None = Field(default=215000000000.0, ge=0)
    """Equivalent Young modulus (XY is lamination plane, Z is rotation axis) [Pa]"""
    Ez: float | None = Field(default=80000000000, ge=0)
    """Equivalent Young modulus (XY is lamination plane, Z is rotation axis) [Pa]"""
    nu_xy: float | None = Field(default=0.3, ge=0)
    """Equivalent Poisson ratio in the XY plane (XY is lamination plane, Z is rotation axis)"""
    nu_xz: float | None = Field(default=0.03, ge=0)
    """Equivalent Poisson ratio in the XZ plane (XY is lamination plane, Z is rotation axis)"""
    nu_yz: float | None = Field(default=0.03, ge=0)
    """Equivalent Poisson ratio in the YZ plane (XY is lamination plane, Z is rotation axis)"""
    Gxz: float | None = Field(default=2000000000, ge=0)
    """Shear modulus in XY plane (XY is lamination plane, Z is rotation axis) [Pa]"""
    Gxy: float | None = Field(default=0, ge=0)
    """Shear modulus in XZ plane (XY is lamination plane, Z is rotation axis) [Pa]"""
    Gyz: float | None = Field(default=2000000000, ge=0)
    """Shear modulus in YZ plane (XY is lamination plane, Z is rotation axis) [Pa]"""
