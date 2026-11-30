# v2
# Experimental pydantic model generated from Generator/ClassesRef/Import/ImportVectorField.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pydantic import Field

from pyleecan.Classes_pydantic._legacy_model import LegacyModel
from pyleecan.Classes_pydantic.import_data.import_data import ImportData
from pyleecan.Classes_pydantic.scidatatool.vector_field import VectorField

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.scidatatool.data_nd import DataND


class ImportVectorField(LegacyModel):
    """Abstract class for Data Import/Generation

    Attributes
    ----------
    components : {ImportData}
        Dict of components (e.g. {"radial": ImportData})
        Default: {}
    name : str
        Name of the vector field
        Default: ""
    symbol : str
        Symbol of the vector field
        Default: ""
    """

    components: dict[str, ImportData] = Field(default_factory=dict)
    """Dict of components (e.g. {"radial": ImportData})"""
    name: str = ""
    """Name of the vector field"""
    symbol: str = ""
    """Symbol of the vector field"""

    _package: ClassVar[str] = "Import"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Import.ImportVectorField.get_data
    def get_data(self) -> VectorField:
        """Generate VectorField object

        Parameters
        ----------
        self : ImportVectorField
            An ImportVectorField object

        Returns
        -------
        VectField: VectorField
            The generated VectorField object

        """

        comp_dict: dict[str, DataND] = {}
        for key, component in self.components.items():
            comp_dict[key] = component.get_data()

        VectField = VectorField(
            name=self.name, symbol=self.symbol, components=comp_dict
        )

        return VectField
