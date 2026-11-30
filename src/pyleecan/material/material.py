from __future__ import annotations

from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.material.mat_economical import MatEconomical
from pyleecan.material.mat_electrical import MatElectrical
from pyleecan.material.mat_ht import MatHT
from pyleecan.material.mat_magnetics import MatMagnetics
from pyleecan.material.mat_structural import MatStructural


class Material(PyleecanModel):
    """Material

    Attributes
    ----------
    name : str
        name of the material
        Default: "Material"
    is_isotropic : bool
        If Isotropic, uniformity in all orientations
        Default: False
    elec : MatElectrical
        Electrical properties of the material
        Default: MatElectrical()
    mag : MatMagnetics or None
        Magnetic properties of the material
        Default: MatMagnetics()
    struct : MatStructural
        Structural properties of the material
        Default: MatStructural()
    HT : MatHT
        Heat Transfer properties of the material
        Default: MatHT()
    eco : MatEconomical
        Economical properties of the material
        Default: MatEconomical()
    desc : str
        material description
        Default: "Material description"
    path : str
        Path to the material file
        Default: ""
    """

    name: str = "Material"
    """name of the material"""
    is_isotropic: bool = False
    """If Isotropic, uniformity in all orientations"""
    elec: MatElectrical = Field(default_factory=lambda: MatElectrical())
    """Electrical properties of the material"""
    mag: MatMagnetics | None = Field(default_factory=lambda: MatMagnetics())
    """Magnetic properties of the material"""
    struct: MatStructural = Field(default_factory=lambda: MatStructural())
    """Structural properties of the material"""
    HT: MatHT = Field(default_factory=lambda: MatHT())
    """Heat Transfer properties of the material"""
    eco: MatEconomical = Field(default_factory=lambda: MatEconomical())
    """Economical properties of the material"""
    desc: str = "Material description"
    """material description"""
    path: str = ""
    """Path to the material file"""

    def needed_mag(self) -> MatMagnetics:
        """Magnetic properties of the material, which must have some"""
        return needed(self.mag, "the magnetic properties")
