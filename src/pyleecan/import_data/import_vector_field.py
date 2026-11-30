from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.import_data.import_data import ImportData
from pyleecan.scidatatool.vector_field import VectorField

if TYPE_CHECKING:
    from pyleecan.scidatatool.data_nd import DataND


class ImportVectorField(PyleecanModel):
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
