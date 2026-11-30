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
