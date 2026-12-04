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
    name : str, default "Material"
        name of the material
    is_isotropic : bool, default False
        If Isotropic, uniformity in all orientations
    elec : MatElectrical, default MatElectrical()
        Electrical properties of the material
    mag : MatMagnetics or None, default MatMagnetics()
        Magnetic properties of the material
    struct : MatStructural, default MatStructural()
        Structural properties of the material
    HT : MatHT, default MatHT()
        Heat Transfer properties of the material
    eco : MatEconomical, default MatEconomical()
        Economical properties of the material
    desc : str, default "Material description"
        material description
    path : str, default ""
        Path to the material file
    """

    name: str = "Material"
    is_isotropic: bool = False
    elec: MatElectrical = Field(default_factory=lambda: MatElectrical())
    mag: MatMagnetics | None = Field(default_factory=lambda: MatMagnetics())
    struct: MatStructural = Field(default_factory=lambda: MatStructural())
    HT: MatHT = Field(default_factory=lambda: MatHT())
    eco: MatEconomical = Field(default_factory=lambda: MatEconomical())
    desc: str = "Material description"
    path: str = ""

    def needed_mag(self) -> MatMagnetics:
        """Magnetic properties of the material, which must have some"""
        return needed(self.mag, "the magnetic properties")
