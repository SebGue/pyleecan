    import numpy as np

    from ....Functions.SciDataTool import NormError, UnitError
    from ....Functions.SciDataTool.conversions import convert as convert_unit
    from ....Functions.SciDataTool.conversions import to_dB, to_dBA


    def _convert(self, values, unit, is_norm, is_squeeze, axes_list):
        """Returns the values of the field transformed or converted.
        Parameters
        ----------
        self: Data
            a Data object
        values: ndarray
            array of the field
        unit: str
            Unit requested by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        Returns
        -------
        values: ndarray
            values of the field
        """

        if is_squeeze:
            values = np.squeeze(values)

        if unit == self.unit or unit == "SI":
            if is_norm:
                try:
                    values = self.normalizations["ref"].normalize(values)
                except Exception:
                    raise NormError("Reference value not specified for normalization")
        elif unit == "dB":
            ref_value = 1.0
            if "ref" in self.normalizations:
                ref_value *= self.normalizations["ref"].ref
            values = to_dB(np.abs(values), self.unit, ref_value)
        elif unit == "dBA":
            ref_value = 1.0
            if "ref" in self.normalizations:
                ref_value *= self.normalizations["ref"].ref
            is_match = False
            for axis in axes_list:
                if axis.name == "freqs" or axis.corr_name == "freqs":
                    if axis.corr_values is not None and axis.unit not in [
                        "SI",
                        axis.corr_unit,
                    ]:
                        axis_values = axis.corr_values
                    else:
                        axis_values = axis.values
                    index = axis.index
                    values = np.apply_along_axis(
                        to_dBA, index, values, axis_values, self.unit, ref_value
                    )
                    is_match = True
                elif axis.name == "frequency":
                    if axis.corr_values is None:
                        axis_values = axis.values
                    else:
                        axis_values = axis.corr_values
                    index = axis.index
                    values = np.apply_along_axis(
                        to_dBA, index, values, axis_values, self.unit, ref_value
                    )
                    is_match = True
            if not is_match:
                axis_names = [axis.name for axis in self.axes]
                if "speed" in axis_names and "order" in axis_names:
                    freqs = self._get_freqs()
                    freqs = freqs.ravel("C")
                    shape = values.shape
                    values = values.reshape(freqs.shape + shape[2:])
                    values = np.apply_along_axis(
                        to_dBA, 0, values, freqs, self.unit, ref_value
                    )
                    values = values.reshape(shape)
                else:
                    raise UnitError(
                        "dBA conversion only available for fft with frequencies"
                    )
        elif unit in self.normalizations:
            values = self.normalizations.get(unit).normalize(values)
        else:
            values = convert_unit(values, self.unit, unit)

        return values
    from numpy import take


    def _extract_slices(self, values, axes_list):
        """Returns the values of the field (with symmetries and transformations).
        Parameters
        ----------
        self: Data
            a Data object
        values: ndarray
            array of the field
        axes_list: list
            a list of RequestedAxis objects
        Returns
        -------
        values: ndarray
            values of the field
        """

        axes_dict_other = {}

        # Extract the slices of the field
        for index, axis in enumerate(self.axes):
            is_match = False
            for axis_requested in axes_list:
                if axis.name == axis_requested.corr_name:
                    is_match = True
                    if (
                        axis_requested.indices is not None
                        and axis_requested.transform != "fft"
                    ):
                        values = take(values, axis_requested.indices, axis=index)
            if not is_match:  # Axis was not specified -> take slice at the first value
                axes_dict_other[axis.name] = [axis.get_values()[0], axis.unit]
                values = take(values, [0], axis=index)
        return values, axes_dict_other
