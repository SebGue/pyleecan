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
