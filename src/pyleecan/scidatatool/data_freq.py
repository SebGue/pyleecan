    from numpy import any as np_any

    from ....Functions.SciDataTool.sum_convolution import (
        get_sum_amplitudes,
        get_sum_indices,
    )


    def sum(
        self,
        other,
        tol_freq=1e-4,
        name=None,
        symbol=None,
        unit=None,
        normalizations=None,
    ):
        """Merge two DataFreq objects

        Parameters
        ----------
        self : DataFreq
            A DataFreq object
        other : DataFreq
            Another DataFreq object
        tol_freq: float
            Absolute tolerance value to filter harmonic orders by their frequency value
        name: str
            name
        symbol: str
            symbol
        unit: str
            unit
        normalizations: {Normalization}
            Dict of normalization objects

        Returns
        -------
        result : Spectrum
            DataFreq object resulting from summing both DataFreq objects
        """

        if not isinstance(other, type(self)):
            raise Exception("other is not a DataFreq object")

        if len(self.axes) > 1:
            raise Exception("self contains more than one axis")

        if len(other.axes) > 1:
            raise Exception("other contains more than one axis")

        if self.axes[0].name != "freqs":
            raise Exception("self axis is not frequency axis")
        else:
            freqs1 = self.axes[0].get_values()
            if np_any(freqs1) < 0:
                raise Exception("self contains negative frequency values")

        if other.axes[0].name != "freqs":
            raise Exception("other axis is not frequency axis")
        else:
            freqs2 = other.axes[0].get_values()
            if np_any(freqs2) < 0:
                raise Exception("other contains negative frequency values")

        # Fill metadata
        if name is None:
            name = self.name
        if symbol is None:
            symbol = self.symbol
        if unit is None:
            unit = self.unit
        if normalizations is None:
            normalizations = self.normalizations

        # Compute spectrum orders resulting from convolution
        freqs_un, I0b = get_sum_indices(freqs1, freqs2, tol_freq)

        # Compute spectrum amplitudes resulting from convolution
        amp = get_sum_amplitudes(self.values, other.values, I0b)

        # Create Frequency axis
        Freqs = self.axes[0].copy()
        Freqs.values = freqs_un

        # Create DataFreq resulting from convolution
        result = type(self)(
            name=name,
            unit=unit,
            symbol=symbol,
            axes=[Freqs],
            values=amp,
            normalizations=normalizations,
        )

        return result
    def to_datadual(self, datatime=None):
        """Creates a DataDual object.
        Parameters
        ----------
        self : DataFreq
            a DataFreq object
        datatime : DataTime
            a DataTime object
        Returns
        -------
        a DataDual object
        """

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.DataDual", fromlist=["DataDual"])
        DataDual = module.DataDual

        # Fill DataDual object with fourier data
        datadual = DataDual(
            name=self.name,
            symbol=self.symbol,
            unit=self.unit,
            normalizations=self.normalizations.copy(),
            axes_df=self.axes,
            values_df=self.values,
        )

        # Add time/space data (from input or using ifft)
        if datatime is None:
            datatime = self.freq_to_time()
        datadual.axes_dt = datatime.axes
        datadual.values_dt = datatime.values

        return datadual
