"""Class for fields defined in both time and freq domains."""

from __future__ import annotations


from pyleecan._core.pyleecan_model import NDArray
from pyleecan.scidatatool.data import Data
from pyleecan.scidatatool.data_nd import DataND
from pyleecan.scidatatool.data_time import DataTime


class DataDual(DataND):
    """Class for fields defined in both time and freq domains.

    ``axes`` and ``values`` are those of the domain used last (``get_along``).

    Attributes
    ----------
    axes_dt : [Data]
        List of the Data1D objects corresponding to the axes in time/space domain
    values_dt : ndarray
        Values of the field in time/space domain
    axes_df : [Data]
        List of the Data1D objects corresponding to the axes in fourier domain
    values_df : ndarray
        Values of the field in fourier domain
    """

    axes_dt: list[Data]
    """List of the Data1D objects corresponding to the axes in time/space domain"""
    values_dt: NDArray
    """Values of the field in time/space domain"""
    axes_df: list[Data]
    """List of the Data1D objects corresponding to the axes in fourier domain"""
    values_df: NDArray
    """Values of the field in fourier domain"""

    def dqh2n(
        self, n: int, is_n_rms: bool = False, phase_dir: int | None = None
    ) -> DataTime:
        """Dqh to n phase coordinate transformation of the time data.

        Parameters
        ----------
        self : DataDual
            A DataDual object
        n : int
            number of phases
        is_n_rms : bool
            True to return n currents in rms value, False to return peak values (Pyleecan convention)
        phase_dir : int
            direction of phase distribution: +/-1 (-1 clockwise) to enforce

        Returns
        -------
        data_n : DataTime
            data object containing values over time in n phase frame
        """

        data_time = DataTime(
            name=self.name,
            unit=self.unit,
            symbol=self.symbol,
            axes=self.axes_dt,
            values=self.values_dt,
            normalizations=self.normalizations,
            is_real=self.is_real,
        )
        return data_time.dqh2n(n=n, is_n_rms=is_n_rms, phase_dir=phase_dir)

    def get_along(
        self,
        *args,
        unit: str = "SI",
        is_norm: bool = False,
        axis_data: dict | None = {},
        is_squeeze: bool = True,
        is_magnitude: bool = False,
        corr_unit=None,
    ):
        """Returns the ndarray of the field, using conversions and symmetries if needed.

        Parameters
        ----------
        self: DataDual
            a DataDual object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        unit: str
            Unit requested by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        axis_data: dict
            user-input axis values, by axis name
        is_squeeze : bool
            True to remove the dimensions of length 1 of the values
        is_magnitude : bool
            True to compute the magnitude
        corr_unit : str, optional
            Unit of the values given to the method, if it is not the one of the object

        Returns
        -------
        list of 1Darray of axes values, ndarray of field values
        """

        # Get best attributes (time/space or fourier)
        if self.is_freq(*args):
            self.axes = self.axes_df
            self.values = self.values_df
        else:
            self.axes = self.axes_dt
            self.values = self.values_dt

        # Call DataND.get_along()
        return super(type(self), self).get_along(
            *args,
            unit=unit,
            is_norm=is_norm,
            axis_data=axis_data,
            is_squeeze=is_squeeze,
            is_magnitude=is_magnitude,
            corr_unit=corr_unit,
        )

    def get_axes(self, *args):
        """Returns the list of axes.

        Parameters
        ----------
        self: DataDual
            a DataDual object
        args : list
            list of axes names
        Returns
        -------
        axes_list : list of axes (Data)
        """

        axes = self.axes_dt + self.axes_df
        if len(args) > 0:
            axes_list = []
            for name in args:
                for axis in axes:
                    if axis.name == name:
                        axes_list.append(axis)
        else:
            axes_list = axes

        return axes_list

    @staticmethod
    def is_freq(*args):
        """Determine if input args require FreqPart."""
        is_freq = False
        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]
        for arg in args:
            if "freqs" in arg or "wavenumber" in arg:
                is_freq = True
                break
        return is_freq

    def n2dqh(self, is_dqh_rms: bool = True, phase_dir: int | None = None) -> DataTime:
        """N phases to dqh equivalent coordinate transformation of the time data.

        Parameters
        ----------
        self : DataDual
            A DataDual object
        is_dqh_rms : bool
            True to return dq currents in rms value (Pyleecan convention), False to return peak values
        phase_dir : int
            direction of phase distribution: +/-1 (-1 clockwise) to enforce

        Returns
        -------
        data_dqh : DataTime
            data object transformed in dqh frame
        """

        data_time = DataTime(
            name=self.name,
            unit=self.unit,
            symbol=self.symbol,
            axes=self.axes_dt,
            values=self.values_dt,
            normalizations=self.normalizations,
            is_real=self.is_real,
        )
        return data_time.n2dqh(is_dqh_rms=is_dqh_rms, phase_dir=phase_dir)
