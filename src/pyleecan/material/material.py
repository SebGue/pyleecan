"""Material: electrical, magnetic, structural, heat transfer and economical properties."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.material.mat_economical import MatEconomical
from pyleecan.material.mat_electrical import MatElectrical
from pyleecan.material.mat_ht import MatHT
from pyleecan.material.mat_magnetics import MatMagnetics
from pyleecan.material.mat_structural import MatStructural


class Material(PyleecanModel):
    """Material: electrical, magnetic, structural, heat transfer and economical properties.

    Attributes
    ----------
    name : str, default "Material"
        Name of the material
    is_isotropic : bool, default False
        If Isotropic, uniformity in all orientations
    elec : MatElectrical, default MatElectrical()
        Electrical properties of the material
    mag : MatMagnetics, default MatMagnetics()
        Magnetic properties of the material
    struct : MatStructural, default MatStructural()
        Structural properties of the material
    HT : MatHT, default MatHT()
        Heat Transfer properties of the material
    eco : MatEconomical, default MatEconomical()
        Economical properties of the material
    desc : str, default "Material description"
        Material description
    path : str, default ""
        Path to the material file
    """

    _none_is_default: ClassVar[tuple[str, ...]] = ("mag",)
    """Fields whose None in a file means their default value"""

    name: str = "Material"
    """Name of the material"""
    is_isotropic: bool = False
    """If Isotropic, uniformity in all orientations"""
    elec: MatElectrical = Field(default_factory=lambda: MatElectrical())
    """Electrical properties of the material"""
    mag: MatMagnetics = Field(default_factory=lambda: MatMagnetics())
    """Magnetic properties of the material"""
    struct: MatStructural = Field(default_factory=lambda: MatStructural())
    """Structural properties of the material"""
    HT: MatHT = Field(default_factory=lambda: MatHT())
    """Heat Transfer properties of the material"""
    eco: MatEconomical = Field(default_factory=lambda: MatEconomical())
    """Economical properties of the material"""
    desc: str = "Material description"
    """Material description"""
    path: str = ""
    """Path to the material file"""

    def comp_mass(self, volume: float) -> float:
        """Mass of a volume of the material.

        Parameters
        ----------
        volume : float
            Volume [m**3]

        Returns
        -------
        mass : float
            Mass [kg]

        Raises
        ------
        ValueError
            The density of the material is not given (struct.rho)
        """
        if self.struct.rho is None:
            raise ValueError(f"The density of {self.name} is not given (struct.rho)")
        return volume * self.struct.rho
