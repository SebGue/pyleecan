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
    from numpy import take

    from ....Functions.SciDataTool.symmetries import (
        rebuild_symmetries as rebuild_symmetries_fct,
    )


    def _rebuild_symmetries(
        self,
        values,
        axes_list,
    ):
        """Reconstructs the field of a Data object taking symmetries into account
        Parameters
        ----------
        self: Data
            a Data object
        values: ndarray
            ndarray of a field
        axes_list: list
            a list of RequestedAxis objects
        Returns
        -------
        ndarray of the reconstructed field
        """

        for axis in axes_list:
            if (
                axis.transform != "fft"
                and axis.is_pattern
                and (
                    axis.extension
                    not in [
                        "max",
                        "min",
                        "sum",
                        "rss",
                        "mean",
                        "rms",
                        "integrate",
                        "integrate_local",
                        "derivate",
                        "smallestperiod",
                    ]
                    and axis.indices is None
                )
            ):
                values = take(values, axis.rebuild_indices, axis.index)
            elif axis.transform != "fft" and axis.extension in [
                "whole",
                "interval",
                "oneperiod",
                "antiperiod",
                "smallestperiod",
            ]:
                if axis.extension == "smallestperiod":
                    is_smallestperiod = True
                    is_oneperiod = False
                    is_antiperiod = False
                elif axis.extension == "antiperiod":
                    is_smallestperiod = False
                    is_oneperiod = False
                    is_antiperiod = True
                elif axis.extension == "oneperiod":
                    is_smallestperiod = False
                    is_oneperiod = True
                    is_antiperiod = False
                # Ignore symmetries if fft axis
                elif axis.name in ["freqs", "wavenumber"] or (
                    axis.transform == "ifft"
                    # and len(axis.values) != len(axis.corr_values)
                    and len(axis.values) == values.shape[axis.index]
                ):
                    is_smallestperiod = True
                    is_oneperiod = False
                    is_antiperiod = False
                else:
                    is_smallestperiod = False
                    is_oneperiod = False
                    is_antiperiod = False

                # Rebuild symmetries
                axis_symmetries = self.axes[axis.index].symmetries
                if is_oneperiod:
                    if "antiperiod" in axis_symmetries:
                        nper = axis_symmetries["antiperiod"]
                        axis_symmetries["antiperiod"] = 2
                        values = rebuild_symmetries_fct(values, axis.index, axis_symmetries)
                        axis_symmetries["antiperiod"] = nper
                elif not is_smallestperiod and not is_antiperiod:
                    values = rebuild_symmetries_fct(values, axis.index, axis_symmetries)
        return values
    from numpy import array, squeeze

    from ....Classes._check import check_dimensions, check_var


    def _set_values(self, value):
        """setter of values"""
        if type(value) is int and value == -1:
            value = array([])
        elif type(value) is list:
            try:
                value = array(value)
            except:
                pass
        check_var("values", value, "ndarray")

        # Check dimensions
        if value is not None:
            value = squeeze(value)
        value = check_dimensions(value, self.axes)
        self._values = value
    import numpy as np

    from ....Functions.Load.import_class import import_class
    from ....Functions.SciDataTool.change_referential import (
        change_referential_spectrum,
        change_referential_waveform,
    )


    def change_referential(
        self,
        rotation_speed,
        is_waveform,
        atol=1e-9,
        axes_list_change=list(),
        arg_list=list(),
        freqs_new=np.array([]),
        I1=np.array([]),
        Irf_un=np.array([]),
        sym_t_new=dict(),
        ta_in=tuple(),
        ta_out=tuple(),
        atol_freq=1e-6,
    ):
        """Change referential of a SciDataTool DataND object

        Parameters
        ----------
        self : DataND
            a DataND object
        rotation_speed : float
            rotation speed [rpm]
        is_waveform: bool
            True to perform referential change in waveform domain (time/space) otherwise perform it in spectral domain (freqs/wavenumber)
        atol: float
            Absolute tolerance under which amplitudes are assumed to be 0
        axes_list_change : [Data]
            Axes list to be stored in referential changed DataFreq
        arg_list: list
            List of strings to call get_along
        freqs_new : ndarray
            frequencies vector in the new rotating referential
        I1 : ndarray
            Array of component indices in new spectrum
        Irf_un: ndarray
            Array of indices of unique frequency/wavenumber couples
        ta_in: tuple
            Tuple of input time/angle meshgrids
        ta_out: tuple
            Tuple of output time/angle meshgrids
        atol_freq: float
            Absolute tolerance under which frequencies are assumed to be equal

        Returns
        -------
        data_new : DataND
            a DataND object in new referential
        axes_list_change : [Data]
            Axes list to be stored in changed DataND
        arg_list: list
            List of strings to call get_along
        freqs_new : ndarray
            frequencies vector in the new rotating referential
        I1 : ndarray
            Array of component indices in new spectrum
        Irf_un: ndarray
            Array of indices of unique frequency/wavenumber couples
        ta_in: tuple
            Tuple of input time/angle meshgrids
        ta_out: tuple
            Tuple of output time/angle meshgrids

        """

        Data1D = import_class("pyleecan.Classes", "Data1D")
        DataLinspace = import_class("pyleecan.Classes", "DataLinspace")
        DataPattern = import_class("pyleecan.Classes", "DataPattern")

        if is_waveform:
            DataClass = import_class("pyleecan.Classes", "DataTime")
        else:
            DataClass = import_class("pyleecan.Classes", "DataFreq")

        # Get axes list
        axes_list = self.get_axes()
        axes_name = [axis.name for axis in axes_list]

        if len(arg_list) == 0:
            # Get fft along frequency axis (keep other axes)
            arg_list = list()
            for axis in axes_list:
                if axis.name == "time":
                    if is_waveform:
                        arg_list.append("time[oneperiod]")
                    else:
                        arg_list.append("freqs")
                elif axis.name == "angle":
                    if is_waveform:
                        arg_list.append("angle[oneperiod]")
                    else:
                        arg_list.append("wavenumber")
                elif axis.name == "z" and isinstance(axis, DataPattern):
                    arg_list.append("z[smallestpattern]")
                else:
                    arg_list.append(axis.name)

        # Referential changed is requested in waveform domain if time is in arg_list
        is_waveform = "time[oneperiod]" in arg_list

        if not is_waveform and hasattr(self, "is_real"):
            # Force non real data to get all spectrum
            is_real = self.is_real
            self.is_real = False
        else:
            is_real = True

        # Extract data from vectorfield on one period
        result = self.get_along(*arg_list, is_squeeze=False)
        values = result[self.symbol]

        if is_waveform:
            # Get axes values
            time0 = result["time"]
            angle0 = result["angle"]

            # Check requested time anti-periodicity
            is_aper_t = "antiperiod" in sym_t_new

            # Get angle periodicity on one period
            per_a, is_aper_a = axes_list[1].get_periodicity()
            per_a = int(per_a / 2) if is_aper_a else per_a

            val_new, time_new, angle_new, ta_in, ta_out = change_referential_waveform(
                values,
                time0,
                angle0,
                rotation_speed,
                is_aper_a,
                is_aper_t,
                ta_in,
                ta_out,
            )
        else:
            freqs = result["freqs"]
            wavenumber = result["wavenumber"]

            val_new, freqs_new, I1, Irf_un = change_referential_spectrum(
                freqs,
                wavenumber,
                rotation_speed,
                values,
                atol=atol,
                freqs_new=freqs_new,
                I1=I1,
                Irf_un=Irf_un,
                is_double_f0=is_real and "freqs" in axes_name,
                atol_freq=atol_freq,
            )

            if is_real:
                # Adapt spectrum amplitude
                if "time" in axes_name:
                    # Input data is DataTime, FFT has just been performed in four quadrants
                    # so all amplitudes are multiplied by 2 after restriction to positive frequencies
                    coeff = 2
                else:
                    # Input data is DataFreq, since data is a real spectrum no need to multiply again
                    # all harmonics by two
                    coeff = 1

                # Restrict spectrum to positive frequencies only and multiply amplitudes by coeff
                Ifreq_pos = freqs_new >= 0
                freqs_store = freqs_new[Ifreq_pos]
                val_new = val_new[Ifreq_pos] * coeff
                val_new[0] = val_new[0] / coeff
            else:
                freqs_store = freqs_new

        if len(axes_list_change) == 0:
            axes_list_change = list()
            for axis in axes_list:
                if axis.name == "time" and is_waveform:
                    axis_new = axis.copy()
                    axis_new.symmetries = sym_t_new
                    axis_new.number = time_new.size
                    if isinstance(axis_new, DataLinspace):
                        axis_new.final = time_new[-1]
                        axis_new.include_endpoint = True
                    else:
                        axis_new.values = time0

                elif axis.name == "angle" and is_waveform:
                    axis_new = axis.copy()
                    if is_aper_a:
                        axis_new.symmetries = {"antiperiod": int(2 * per_a)}
                    else:
                        axis_new.symmetries = {"period": per_a}
                    axis_new.number = angle_new.size
                    if isinstance(axis_new, DataLinspace):
                        axis_new.final = angle_new[-1]
                        axis_new.include_endpoint = True
                    else:
                        axis_new.values = angle_new

                elif axis.name == "freqs" or (axis.name == "time" and not is_waveform):
                    axis_new = Data1D(
                        name="freqs",
                        unit="Hz",
                        values=freqs_store,
                        normalizations=axis.normalizations.copy(),
                        symmetries=dict(),  # Don't keep time symmetries, FFT inverse requests axis_data
                    )

                elif axis.name == "wavenumber" or (
                    axis.name == "angle" and not is_waveform
                ):
                    axis_new = Data1D(
                        name="wavenumber",
                        unit="dimless",
                        values=wavenumber,
                        normalizations=axis.normalizations.copy(),
                        symmetries=axis.symmetries.copy(),
                    )

                else:
                    axis_new = axis.copy()

                axes_list_change.append(axis_new)

        data_new = DataClass(
            name=self.name,
            symbol=self.symbol,
            unit=self.unit,
            axes=axes_list_change,
            values=val_new,
            normalizations=self.normalizations.copy(),
            is_real=is_real,
        )

        if not is_waveform and hasattr(self, "is_real"):
            # Reset data
            self.is_real = is_real

        return data_new, axes_list_change, arg_list, freqs_new, I1, Irf_un, ta_in, ta_out
    from ....Functions.SciDataTool.interpolations import (
        get_common_base,
        get_interpolation,
    )


    def compare_along(self, *args, data_list=[], unit="SI", is_norm=False):
        """Returns the ndarrays of both fields interpolated in the same axes, using conversions and symmetries if needed.
        Parameters
        ----------
        self: Data
            a Data object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        data_list: list
            list of Data objects to compare
        unit: str
            Unit requested by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        Returns
        -------
        list of 1Darray of axis values, ndarrays of fields
        """
        if data_list == []:
            return self.get_along(args, unit=unit, is_norm=is_norm)
        else:
            # Extract requested axes + field values
            results = self.get_along(args, unit=unit, is_norm=is_norm)
            values = results.pop(self.symbol)
            axes_list = results.pop("axes_list")
            axes_dict_other = results.pop("axes_dict_other")
            axes = results
            data_axis_values = []
            data_values = []
            return_dict = {}
            for data in data_list:
                results = data.get_along(args, unit=unit, is_norm=is_norm)
                data_values.append(results.pop(data.symbol))
                data_axis_values.append(results)
            # Get the common bases
            common_axis_values = {}
            for axis in axes.keys():
                common_axis_values[axis] = axes[axis]
                for i, data in enumerate(data_list):
                    common_axis_values[axis] = get_common_base(
                        common_axis_values[axis], data_axis_values[i][axis]
                    )
                # Interpolate over common axis values
                values = get_interpolation(values, axes[axis], common_axis_values[axis])
                for i, data in enumerate(data_list):
                    data_values[i] = get_interpolation(
                        data_values[i],
                        data_axis_values[i][axis],
                        common_axis_values[axis],
                    )
                return_dict[axis] = common_axis_values[axis]
            # Return axis and values
            return_dict[self.symbol] = values
            return_dict["axes_list"] = axes_list
            return_dict["axes_dict_other"] = axes_dict_other
            for i, data in enumerate(data_list):
                return_dict[data.symbol + "_" + str(i)] = data_values[i]
            return return_dict
    from ....Functions.SciDataTool.interpolations import (
        get_common_base,
        get_interpolation,
    )


    def compare_magnitude_along(self, *args, unit="SI", data_list=[], is_norm=False):
        """Returns the ndarrays of both fields interpolated in the same axes, using conversions and symmetries if needed.
        Parameters
        ----------
        self: Data
            a Data object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        data_list: list
            list of Data objects to compare
        unit: str
            Unit requested by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        Returns
        -------
        list of 1Darray of axis values, ndarrays of fields
        """
        if data_list == []:
            return self.get_magnitude_along(args, unit=unit, is_norm=is_norm)
        else:
            # Extract requested axes + field values
            results = self.get_magnitude_along(args, unit=unit, is_norm=is_norm)
            values = results.pop(self.symbol)
            axes_list = results.pop("axes_list")
            axes_dict_other = results.pop("axes_dict_other")
            axes = results
            data_axis_values = []
            data_values = []
            return_dict = {}
            for data in data_list:
                results = data.get_magnitude_along(args, unit=unit, is_norm=is_norm)
                data_values.append(results.pop(data.symbol))
                data_axis_values.append(results)
            # Get the common bases
            common_axis_values = {}
            for axis in axes.keys():
                common_axis_values[axis] = axes[axis]
                for i, data in enumerate(data_list):
                    common_axis_values[axis] = get_common_base(
                        common_axis_values[axis], data_axis_values[i][axis]
                    )
                # Interpolate over common axis values
                values = get_interpolation(values, axes[axis], common_axis_values[axis])
                for i, data in enumerate(data_list):
                    data_values[i] = get_interpolation(
                        data_values[i],
                        data_axis_values[i][axis],
                        common_axis_values[axis],
                    )
                return_dict[axis] = common_axis_values[axis]
            # Return axis and values
            return_dict[self.symbol] = values
            return_dict["axes_list"] = axes_list
            return_dict["axes_dict_other"] = axes_dict_other
            for i, data in enumerate(data_list):
                return_dict[data.symbol + "_" + str(i)] = data_values[i]
            return return_dict
    from ....Functions.SciDataTool.interpolations import (
        get_common_base,
        get_interpolation,
    )


    def compare_phase_along(self, *args, unit="SI", data_list=[], is_norm=False):
        """Returns the ndarrays of both fields interpolated in the same axes, using conversions and symmetries if needed.
        Parameters
        ----------
        self: Data
            a Data object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        data_list: list
            list of Data objects to compare
        unit: str
            Unit requested by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        Returns
        -------
        list of 1Darray of axis values, ndarrays of fields
        """
        if data_list == []:
            return self.get_phase_along(args, unit=unit, is_norm=is_norm)
        else:
            # Extract requested axes + field values
            results = self.get_phase_along(args, unit=unit, is_norm=is_norm)
            values = results.pop(self.symbol)
            axes_list = results.pop("axes_list")
            axes_dict_other = results.pop("axes_dict_other")
            axes = results
            data_axis_values = []
            data_values = []
            return_dict = {}
            for data in data_list:
                results = data.get_phase_along(args, unit=unit, is_norm=is_norm)
                data_values.append(results.pop(data.symbol))
                data_axis_values.append(results)
            # Get the common bases
            common_axis_values = {}
            for axis in axes.keys():
                common_axis_values[axis] = axes[axis]
                for i, data in enumerate(data_list):
                    common_axis_values[axis] = get_common_base(
                        common_axis_values[axis], data_axis_values[i][axis]
                    )
                # Interpolate over common axis values
                values = get_interpolation(values, axes[axis], common_axis_values[axis])
                for i, data in enumerate(data_list):
                    data_values[i] = get_interpolation(
                        data_values[i],
                        data_axis_values[i][axis],
                        common_axis_values[axis],
                    )
                return_dict[axis] = common_axis_values[axis]
            # Return axis and values
            return_dict[self.symbol] = values
            return_dict["axes_list"] = axes_list
            return_dict["axes_dict_other"] = axes_dict_other
            for i, data in enumerate(data_list):
                return_dict[data.symbol + "_" + str(i)] = data_values[i]
            return return_dict
    import csv
    from os.path import join

    import numpy as np

    from ....Functions.SciDataTool.Plot import unit_dict

    CHAR_LIST = ["$", "{", "}"]


    def export_along(
        self,
        *args,
        is_2D=True,
        unit="SI",
        save_path=None,
        file_name=None,
        file_format="csv",
        is_multiple_files=False,
        plot_options={},
    ):
        """Exports the sliced or interpolated version of the data, using conversions and symmetries if needed, in a file.
        Parameters
        ----------
        self: Data
            a Data object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        unit: str
            Unit requested by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        axis_data: list
            list of ndarray corresponding to user-input data
        file_format: str
            export format ("csv", ...)
        Returns
        -------
        a DataND object
        """

        # If args not specified, write only oneperiod/pattern
        if args == tuple():
            # Dynamic import to avoid loop
            module = __import__("pyleecan.Classes.DataPattern", fromlist=["DataPattern"])
            DataPattern = module.DataPattern
            arg_list = []
            for axis in self.get_axes():
                if isinstance(axis, DataPattern):
                    arg_list.append(axis.name + "[pattern]")
                else:
                    arg_list.append(axis.name + "[oneperiod]")
            args = tuple(arg_list)

        # Get requested data
        if is_2D:
            Xdata, Ydatas, title, xlabel, ylabel, legends = self.plot_2D_Data(
                *args, **plot_options, unit=unit, is_export=True
            )
            axes_list_new = []
            if "for " in title:
                slices = title.split("for ")[1]
            else:
                slices = ""
        else:
            if "is_norm" in plot_options:
                is_norm = plot_options["is_norm"]
            else:
                is_norm = False
            if "axis_data" in plot_options:
                axis_data = plot_options["axis_data"]
            else:
                axis_data = None
            is_fft = False
            for arg in args:
                if "freqs" in arg or "wavenumber" in arg:
                    is_fft = True
            if is_fft:
                results = self.get_magnitude_along(
                    *args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
            else:
                results = self.get_along(
                    *args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
            axes_list = results["axes_list"]

            # Remove slice axes
            axes_list_new = []
            slices = ""
            for axis in axes_list:
                if axis.unit == "SI":
                    axis.unit = unit_dict[axis.name]
                if len(results[axis.name]) == 1:
                    slices += axis.name + "=" + str(results[axis.name][0])
                elif isinstance(results[axis.name], str):
                    slices += axis.name + "=" + results[axis.name]
                else:
                    axes_list_new.append(axis)
            for axis in results["axes_dict_other"]:
                if slices != "":
                    slices = slices + ", "
                slices += axis + "=" + str(results["axes_dict_other"][axis][0])
            if slices != "":
                slices = "sliced at " + slices

        # Default file_name
        if file_name is None:
            file_name = self.symbol + "_Data"

        if file_format == "csv":
            # Write csv files
            # Format: first axis in column, second in row, third in file
            if is_2D or len(axes_list_new) < 3:
                nfiles = 1
            elif len(axes_list_new) == 3 and is_multiple_files:
                nfiles = len(axes_list_new[2].values)
            elif len(axes_list_new) == 3:
                raise Exception(
                    "cannot export more than 2 dimensions in single csv file. Activate is_multiple_files to write in multiple csv files."
                )
            else:
                raise Exception("cannot export more than 3 dimensions in csv file")

            for i in range(nfiles):
                if nfiles > 1:
                    file_name_i = (
                        file_name
                        + "_"
                        + axes_list_new[2].name
                        + str(axes_list_new[2].values[i])
                    )
                    if slices == "":
                        slices = "sliced at "
                    slices_i = (
                        slices
                        + axes_list_new[2].name
                        + "="
                        + str(axes_list_new[2].values[i])
                    )
                else:
                    file_name_i = file_name
                    slices_i = slices
                with open(
                    join(save_path, file_name_i + "." + file_format), "w+", newline=""
                ) as my_csv:
                    csvWriter = csv.writer(my_csv, delimiter=",")
                    # First line: meta-data
                    if unit == "SI":
                        unit = self.unit
                    if "dB" in unit:
                        unit += (
                            " re. " + str(self.normalizations["ref"].ref) + " " + self.unit
                        )

                    meta_data = [self.symbol, self.name, "[" + unit + "]", slices_i]
                    csvWriter.writerow(meta_data)

                    if is_2D:
                        # Second line: axes + second axis values
                        if len(Ydatas) > 1:
                            A2_cell = xlabel + "/" + legends[-1].split("=")[0]
                            second_line = format_matrix(
                                np.insert(
                                    np.array(legends).astype("<U64"),
                                    0,
                                    A2_cell,
                                ),
                                CHAR_LIST,
                            )
                        else:
                            A2_cell = xlabel
                            second_line = [A2_cell]
                        csvWriter.writerow(second_line)

                        # Rest of file: first axis + matrix
                        if len(Ydatas) == 1:
                            field = np.array(Ydatas[0])
                        else:
                            field = np.array(Ydatas)
                        if field.shape[0] != len(Xdata[0]):
                            field = field.T
                        matrix = format_matrix(
                            np.column_stack((np.array(Xdata[0]).T, field)).astype("str"),
                            CHAR_LIST,
                        )
                        csvWriter.writerows(matrix)

                    else:
                        # Second line: axes + second axis values
                        if len(axes_list_new) == 1:
                            A2_cell = (
                                axes_list_new[0].name + "[" + axes_list_new[0].unit + "]"
                            )
                            second_line = [A2_cell]
                        else:
                            A2_cell = (
                                axes_list_new[0].name
                                + "["
                                + axes_list_new[0].unit
                                + "]"
                                + "/"
                                + axes_list_new[1].name
                                + "["
                                + axes_list_new[1].unit
                                + "]"
                            )
                            second_line = format_matrix(
                                np.insert(
                                    results[axes_list_new[1].name].astype("<U64"),
                                    0,
                                    A2_cell,
                                ),
                                CHAR_LIST,
                            )
                        csvWriter.writerow(second_line)

                        # Rest of file: first axis + matrix
                        if len(results[self.symbol].shape) == 1:
                            # Transpose if 1D array
                            field = results[self.symbol].T
                        elif nfiles > 1:
                            # Slice third axis
                            field = np.take(results[self.symbol], i, axis=2)
                        else:
                            field = results[self.symbol]
                        matrix = format_matrix(
                            np.column_stack(
                                (results[axes_list_new[0].name].T, field)
                            ).astype("str"),
                            CHAR_LIST,
                        )
                        csvWriter.writerows(matrix)

        else:
            raise Exception("export format not supported")


    def format_matrix(a, char_list):
        for char in char_list:
            a = np.char.replace(a, char, "")
        return a
    import numpy as np

    from ....Functions.SciDataTool.filter_spectral_leakage import (
        filter_spectral_leakage as filter_spectral_leakage_fct,
    )


    def filter_spectral_leakage(
        self,
        freqs_th,
        axes_list_filt=list(),
        arg_list=list(),
        Wmatf=np.array([]),
        If=np.array([]),
        is_return_calc_data=False,
    ):
        """Filter spectral leakage from a SciDataTool DataND object

        Parameters
        ----------
        self : DataND
            a DataND object
        freqs_th : ndarray
            theoretical frequencies
        axes_list_filt : [Data]
            Axes list to be stored in filtered DataFreq
        arg_list : list
            List of axes arguments to call SciDataTool get_along()
        Wmatf : ndarray
            Filtering matrix
        If: ndarray
            Index of FFT harmonics components used to calculate Wmatf
        is_return_all_args: bool
            True to return all data that can be used to speed calculation for further use

        Returns
        -------
        data_filt : DataND
            a DataND object
        axes_list_filt : [Data]
            Axes list to be stored in filtered DataFreq
        arg_list : list
            List of axes arguments to call SciDataTool get_along()
        Wmatf : ndarray
            Filtering matrix
        If: ndarray
            Index of FFT harmonics components used to calculate Wmatf
        freqs_th : ndarray
            theoretical frequencies
        """

        module = __import__("pyleecan.Classes.DataFreq", fromlist=["DataFreq"])
        DataFreq = module.DataFreq

        module = __import__("pyleecan.Classes.DataPattern", fromlist=["DataPattern"])
        DataPattern = module.DataPattern

        module = __import__("pyleecan.Classes.Data1D", fromlist=["Data1D"])
        Data1D = module.Data1D

        if len(axes_list_filt) == 0 or len(arg_list) == 0:
            # Get fft along frequency axis (keep other axes)
            arg_list = list()  # Reinstantiate a different list
            axes_list = self.get_axes()
            for axis in axes_list:
                if axis.name == "time":
                    arg_list.append("freqs")
                elif axis.name == "angle":
                    arg_list.append("wavenumber")
                elif axis.name == "z" and isinstance(axis, DataPattern):
                    arg_list.append("z[smallestpattern]")
                else:
                    arg_list.append(axis.name)

        is_real = self.is_real
        self.is_real = False  # To have negative frequencies
        result = self.get_along(*arg_list, is_squeeze=False)
        freqs = result["freqs"]
        spectrum = result[self.symbol]

        if Wmatf.size == 0:
            # Get time step
            Time = self.get_axes("time")
            if len(Time) > 0:
                time = Time[0].get_values()
            else:
                result_time = self.get_along("time")
                time = result_time["time"]
            dt = time[1] - time[0]
            Nt = time.size
        else:
            Nt, dt = None, None

        if is_real and np.where(freqs < 0)[0].size == 0:
            # Mirror values to negative frequencies
            If0 = freqs != 0
            spectrum[If0, ...] *= 0.5
            If0[-1] = bool(np.mod(freqs.size, 2) == 0)
            freqs = np.concatenate((-np.flip(freqs), freqs[If0]))
            spectrum = np.concatenate(
                (
                    np.flip(np.conj(spectrum)),
                    spectrum[If0, ...],
                ),
                axis=0,
            )

        # Restrict filtering to negative wavenumber only
        if is_real and "wavenumber" in result:
            wavenumber = result["wavenumber"]
            Irn = wavenumber <= 0
            spectrum = spectrum[:, Irn, ...]

        spectrum_filt, freqs_th, Wmatf, If = filter_spectral_leakage_fct(
            spectrum, freqs, freqs_th, Nt, dt, is_freq_pos=False, Wmatf=Wmatf, If=If
        )

        if is_real:
            # Multiply all components by two except zero frequency component
            spectrum_filt *= 2
            I0 = freqs_th == 0
            spectrum_filt[I0, ...] = 0.5 * spectrum_filt[I0, ...]

            # Keep only positive frequencies
            Ifp = freqs_th >= 0
            freqs_th_store = freqs_th[Ifp]

            # Mirror spectrum
            if "wavenumber" in result:
                # Mirror negative frequencies to negative wavenumbers
                Ifn = ~Ifp
                if freqs_th_store[0] == 0:
                    Ifn[I0] = True
                spectrum_filt = np.concatenate(
                    (
                        spectrum_filt[Ifp, ...],
                        np.flip(np.conj(spectrum_filt[Ifn, 1:-1, ...])),
                    ),
                    axis=1,
                )
            else:
                spectrum_filt = spectrum_filt[Ifp, ...]

        else:
            freqs_th_store = np.array(freqs_th)

        if len(axes_list_filt) == 0:
            axes_list_filt = list()  # Reinstantiate a different list
            axes_list_filt.append(
                Data1D(
                    name="freqs",
                    unit="Hz",
                    values=freqs_th_store,
                    normalizations=axes_list[0].normalizations,
                    symmetries=dict(),
                )
            )

            if "wavenumber" in result:
                axes_list_filt.append(
                    Data1D(
                        name="wavenumber",
                        unit="dimless",
                        values=result["wavenumber"],
                        normalizations=axes_list[1].normalizations,
                        symmetries=dict(),
                    )
                )

            # Copy other axes
            if "angle" in [axis.name for axis in self.axes] or "wavenumber" in [
                axis.name for axis in self.axes
            ]:
                n = 2
            else:
                n = 1
            for axis in axes_list[n:]:
                axes_list_filt.append(axis.copy())

        data_filt = DataFreq(
            name=self.name,
            symbol=self.symbol,
            unit=self.unit,
            axes=axes_list_filt,
            values=spectrum_filt,
            normalizations=self.normalizations,
            is_real=True,
        )

        self.is_real = is_real

        if is_return_calc_data:
            return data_filt, axes_list_filt, arg_list, Wmatf, If, freqs_th

        else:
            return data_filt
