from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.import_data.import_ import Import
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_time import DataTime

if TYPE_CHECKING:
    from pyleecan.scidatatool.data import Data
    from pyleecan.scidatatool.data_nd import DataND


class ImportData(PyleecanModel):
    """Abstract class for Data Import/Generation

    Attributes
    ----------
    axes : [ImportData]
        List of axes of the data
        Default: []
    field : Import or None
        Field (Import object)
        Default: None
    unit : str
        Unit of the field
        Default: "SI"
    name : str
        Name of the field
        Default: ""
    symbol : str
        Symbol of the field
        Default: ""
    normalizations : dict
        Dict of normalizations
        Default: -1
    symmetries : dict
        Dict of symmetries
        Default: -1
    """

    axes: list[ImportData] = Field(default_factory=list)
    """List of axes of the data"""
    field: Import | None = None
    """Field (Import object)"""
    unit: str = "SI"
    """Unit of the field"""
    name: str = ""
    """Name of the field"""
    symbol: str = ""
    """Symbol of the field"""
    normalizations: dict[str, Any] = Field(default_factory=dict)
    """Dict of normalizations"""
    symmetries: dict[str, Any] = Field(default_factory=dict)
    """Dict of symmetries"""

    # Inlined from Methods.Import.ImportData.get_data
    def get_data(self) -> DataND:
        """Generate Data objects

        Parameters
        ----------
        self : ImportData
            An ImportData object

        Returns
        -------
        Data: DataND
            The generated Data object

        """

        axes_list: list[Data] = []
        is_freq = False
        for axis in self.axes:
            if axis.name == "freqs" or axis.name == "wavenumber":
                is_freq = True
            axes_list.append(
                Data1D(
                    values=needed(axis.field, "field").get_data(),
                    name=axis.name,
                    unit=axis.unit,
                    symmetries=axis.symmetries,
                    normalizations=axis.normalizations,
                )
            )

        if is_freq:
            data = DataFreq(
                axes=axes_list,
                values=needed(self.field, "field").get_data(),
                name=self.name,
                symbol=self.symbol,
                unit=self.unit,
                normalizations=self.normalizations,
            )
        else:
            data = DataTime(
                axes=axes_list,
                values=needed(self.field, "field").get_data(),
                name=self.name,
                symbol=self.symbol,
                unit=self.unit,
                normalizations=self.normalizations,
            )

        return data
