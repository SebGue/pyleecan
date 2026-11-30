    from numpy import abs as np_abs
    from numpy import nanmax, nanmin

    from ....Functions.SciDataTool.derivation_integration import (
        antiderivate,
        derivate,
        integrate,
        integrate_local,
        integrate_local_pattern,
    )
    from ....Functions.SciDataTool.sum_mean import (
        my_mean,
        my_sum,
        root_mean_square,
        root_sum_square,
    )


    def _apply_operations(self, values, axes_list, is_magnitude, unit, corr_unit):
        """Returns the values of the field transformed or converted
        Parameters
        ----------
        self: Data
            a Data object
        values: ndarray
            array of the field
        Returns
        -------
        values: ndarray
            values of the field
        """

        # Take magnitude before summing
        if is_magnitude and "dB" not in unit:
            values = np_abs(values)

        # Apply sums, means, etc
        for axis_requested in axes_list:
            # Get axis data
            ax_val = axis_requested.values
            extension = axis_requested.extension
            index = axis_requested.index
            if axis_requested.is_pattern:
                Nper, is_aper = None, None
            else:
                Nper, is_aper = self.axes[index].get_periodicity()
            if axis_requested.name in ["time", "angle", "z"]:
                is_phys = True
                is_freqs = False
            elif axis_requested.name in ["freqs", "frequency"]:
                is_phys = False
                is_freqs = True
            else:
                is_phys = False
                is_freqs = False
            if axis_requested.name in ["freqs", "frequency", "wavenumber"]:
                is_fft = True
            else:
                is_fft = False
            # max over max axes
            if extension in "max":
                values = nanmax(values, axis=index)
            # min over max axes
            elif extension in "min":
                values = nanmin(values, axis=index)
            # sum over sum axes
            elif extension in "sum":
                values = my_sum(
                    values, index, Nper, is_aper, unit, is_fft, corr_unit=corr_unit
                )
            # root sum square over rss axes
            elif extension == "rss":
                values = root_sum_square(
                    values,
                    ax_val,
                    index,
                    Nper,
                    is_aper,
                    is_phys,
                    unit,
                    is_fft,
                    corr_unit=corr_unit,
                )
            # mean value over mean axes
            elif extension == "mean":
                values = my_mean(values, ax_val, index, Nper, is_aper, is_phys, is_fft)
            # RMS over rms axes
            elif extension == "rms":
                values = root_mean_square(
                    values, ax_val, index, Nper, is_aper, is_phys, is_fft
                )
            # integration over integration axes
            elif extension == "integrate":
                values = integrate(values, ax_val, index, Nper, is_aper, is_phys)
            # local integration over integration axes
            elif extension == "integrate_local":
                if axis_requested.name == "z":
                    values, ax_val = integrate_local_pattern(values, ax_val, index)
                    axis_requested.values = ax_val
                else:
                    values = integrate_local(
                        values, ax_val, index, Nper, is_aper, is_phys, is_freqs
                    )
            # antiderivation over antiderivation axes
            elif extension == "antiderivate":
                values = antiderivate(
                    values, ax_val, index, Nper, is_aper, is_phys, is_freqs
                )
            # derivation over derivation axes
            elif extension == "derivate":
                values = derivate(values, ax_val, index, Nper, is_aper, is_phys, is_freqs)

        if is_magnitude and "dB" in unit:  # Correction for negative/small dB/dBA
            values[values < 2] = 0
            values = np_abs(values)

        return values
    from ....Functions.SciDataTool import axes_dict, rev_axes_dict


    def _comp_axes(self, axes_list):
        """Completes the RequestedAxis objects in axes_list.
        Parameters
        ----------
        self: Data
            a Data object
        axes_list: list
            a list of RequestedAxis objects
        Returns
        -------
        list of RequestedAxis objects + transformations
        """

        transforms = []
        # Check if the requested axis is defined in the Data object
        for axis_requested in axes_list[:]:
            axis_name = axis_requested.name
            for index, axis in enumerate(self.axes):
                if axis.name == axis_name:
                    axis_requested.index = index
                    axis_requested.corr_name = axis_name
                    axis_requested.corr_unit = axis.unit
                    axis_requested.is_components = axis.is_components
                    if axis_name in rev_axes_dict.keys():
                        axis_requested.transform = "fft_axis"
                        transforms.append("fft")
            if axis_requested.index is None:
                # Check if requested axis is in correspondance dicts
                if axis_name in axes_dict.keys():
                    for index, axis in enumerate(self.axes):
                        if axis.name == axes_dict[axis_name][0]:
                            axis_requested.corr_name = axes_dict[axis_name][0]
                            axis_requested.corr_unit = axes_dict[axis_name][2]
                            axis_requested.is_components = axis.is_components
                            axis_requested.operation = (
                                axes_dict[axis_name][0] + "_to_" + axis_name
                            )
                            axis_requested.transform = axes_dict[axis_name][1]
                            transforms.append(axes_dict[axis_name][1])
                            axis_requested.index = index
                    if axis_requested.index is None:
                        # Axis does not exist and is ignored
                        axes_list.remove(axis_requested)
                elif axis_name in rev_axes_dict.keys():
                    for index, axis in enumerate(self.axes):
                        if axis.name == rev_axes_dict[axis_name][0]:
                            axis_requested.corr_name = rev_axes_dict[axis_name][0]
                            axis_requested.corr_unit = rev_axes_dict[axis_name][2]
                            axis_requested.is_components = axis.is_components
                            axis_requested.operation = (
                                rev_axes_dict[axis_name][0] + "_to_" + axis_name
                            )
                            axis_requested.transform = rev_axes_dict[axis_name][1]
                            transforms.append(rev_axes_dict[axis_name][1])
                            axis_requested.index = index
                    if axis_requested.index is None:
                        # Axis does not exist and is ignored
                        axes_list.remove(axis_requested)
                else:
                    # Axis does not exist and is ignored
                    axes_list.remove(axis_requested)
        # Extract the requested axes (symmetries + unit)
        for axis_requested in axes_list:
            axis_requested.get_axis(self.axes[axis_requested.index], is_real=self.is_real)
        return axes_list, transforms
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
    from numpy import take


    def _extract_slices_fft(self, values, axes_list):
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

        # Extract the slices of the field
        for index, axis in enumerate(self.axes):
            is_match = False
            for axis_requested in axes_list:
                if axis.name == axis_requested.corr_name:
                    is_match = True
                    if (
                        axis_requested.indices is not None
                        and axis_requested.transform == "fft"
                    ):
                        values = take(values, axis_requested.indices, axis=index)
            if not is_match:  # Axis was not specified -> take slice at the first value
                values = take(values, [0], axis=index)
        return values
    from numpy import take

    from ....Functions.SciDataTool.symmetries import rebuild_symmetries


    def _get_field(self, axes_list):
        """Returns the values of the field (with symmetries and sums).
        Parameters
        ----------
        self: Data
            a Data object
        axes_list: list
            a list of RequestedAxis objects
        Returns
        -------
        values: ndarray
            values of the field
        """

        values = self.values
        for axis_requested in axes_list:
            # Rebuild symmetries when needed
            axis_symmetries = self.axes[axis_requested.index].symmetries

            if axis_requested.is_pattern and (
                axis_requested.transform == "fft"
                or axis_requested.extension
                in [
                    "max",
                    "min",
                    "sum",
                    "rss",
                    "mean",
                    "rms",
                    "integrate",
                    "integrate_local",
                    "derivate",
                    "antiderivate",
                ]
                or axis_requested.indices not in [None, []]
                and max(axis_requested.indices) >= values.shape[axis_requested.index]
            ):
                # DataPattern case where all values are requested
                values = take(values, axis_requested.rebuild_indices, axis_requested.index)
            elif axis_requested.transform == "fft" and "antiperiod" in axis_symmetries:
                # FFT case if axis is anti-periodic
                nper = axis_symmetries["antiperiod"]
                axis_symmetries["antiperiod"] = 2
                values = rebuild_symmetries(values, axis_requested.index, axis_symmetries)
                axis_symmetries["antiperiod"] = nper
            elif (
                axis_requested.indices is not None
                and max(axis_requested.indices) > values.shape[axis_requested.index]
            ):
                # Slicing case where requested indices are among other periods
                values = rebuild_symmetries(values, axis_requested.index, axis_symmetries)
                self.axes[axis_requested.index].symmetries = dict()

        return values
    from numpy import array, meshgrid

    from ....Functions.SciDataTool import AxisError


    def _get_freqs(self):
        """Returns the frequency vector or array, if available.
        Parameters
        ----------
        self: Data
            a Data object
        Returns
        -------
        freqs : frequency vector or array
        """

        axis_names = [axis.name for axis in self.axes]
        axis_norm = [list(axis.normalizations.keys()) for axis in self.axes]

        index = None
        operation = None
        index_speed = None
        index_order = None

        if "freqs" in axis_names:
            index = axis_names.index("freqs")
        elif "frequency" in axis_names:
            index = axis_names.index("frequency")
        elif "time" in axis_names:
            index = axis_names.index("frequency")
            operation = "time_to_freqs"
        elif "speed" in axis_names and "order" in axis_names:
            index_speed = axis_names.index("speed")
            index_order = axis_names.index("order")
            is_norm = False
        else:
            for i, norm in enumerate(axis_norm):
                if "speed" in norm:
                    index_speed = i
                    is_norm = True
            if index_speed is not None and "order" in axis_names:
                index_order = axis_names.index("order")
            else:
                raise AxisError("Cannot compute frequencies from available axes")

        if index is not None:
            freqs = self.get_axes()[index].get_values(operation=operation)
        else:  # f = speed * 60 / order
            if is_norm:
                normalization = "speed"
            else:
                normalization = None
            speed = self.get_axes()[index_speed].get_values(normalization=normalization)
            order_strings = self.get_axes()[index_order].get_values().tolist()
            orders = array([int(s.split(";")[0].replace("H", "")) for s in order_strings])
            os, so = meshgrid(orders, speed)
            freqs = so * 60 / os

        return freqs
    from ....Functions.SciDataTool.interpolations import (
        get_interpolation,
        get_interpolation_step,
    )


    def _interpolate(self, values, axes_list):
        """Returns the values of the field interpolated over the axes values.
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

        # Interpolate over axis values
        for axis_requested in axes_list:
            if axis_requested.input_data is not None:
                if axis_requested.is_step:
                    values = get_interpolation_step(
                        values,
                        axis_requested.values,
                        axis_requested.input_data,
                        axis_requested.index,
                    )
                else:
                    values = get_interpolation(
                        values,
                        axis_requested.values,
                        axis_requested.input_data,
                        axis_requested.index,
                    )
                # Store new axis data into axis_requested.values
                axis_requested.values = axis_requested.input_data
        return values
