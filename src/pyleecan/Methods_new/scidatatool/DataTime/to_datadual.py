from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data_freq import DataFreq


def to_datadual(self, datafreq: DataFreq | None = None):
    """Creates a DataDual object.
    Parameters
    ----------
    self : DataTime
        a DataTime object
    datafreq : DataFreq
        a DataFreq object
    Returns
    -------
    a DataDual object
    """

    # Local import: avoids circular imports
    from ....Classes_pydantic.scidatatool.data_dual import DataDual


    # Fill DataDual object with time/space data
    datadual = DataDual(
        name=self.name,
        symbol=self.symbol,
        unit=self.unit,
        normalizations=self.normalizations.copy(),
        axes_dt=self.axes,
        values_dt=self.values,
    )

    # Add fourier data (from input or using fft)
    if datafreq is None:
        datafreq = self.time_to_freq()
    datadual.axes_df = datafreq.axes
    datadual.values_df = datafreq.values

    return datadual
