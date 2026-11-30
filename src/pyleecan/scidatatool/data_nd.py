    from ....Functions.SciDataTool.fft_functions import comp_fftn, comp_ifftn
    from ....Functions.SciDataTool.fix_axes_order import fix_axes_order
    from ....Functions.SciDataTool.parser import read_input_strings


    def get_along(
        self,
        *args,
        unit="SI",
        is_norm=False,
        axis_data=[],
        is_squeeze=True,
        is_magnitude=False,
        corr_unit=None,
    ):
        """Returns the ndarray of the field, using conversions and symmetries if needed.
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
        Returns
        -------
        list of 1Darray of axes values, ndarray of field values
        """
        # Read the axes input in args
        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args

        # Fix axes order
        args = fix_axes_order([axis.name for axis in self.get_axes()], args)

        axes_list = read_input_strings(args, axis_data)
        # Extract the requested axes (symmetries + unit)
        axes_list, transforms = self._comp_axes(axes_list)
        # Get the field
        values = self._get_field(axes_list)
        # If DataFreq + 1 ifft axis + 1 fft axis: perform ifft on all axes then fft
        save_transforms = None
        save_names = None
        if "ifft" in transforms and "fft" in transforms:
            save_transforms = [axis.transform for axis in axes_list]
            save_names = [axis.name for axis in axes_list]
            for axis in axes_list:
                if axis.name == "freqs":
                    axis.transform = "ifft"
                    axis.name = "time"
                elif axis.name == "wavenumber":
                    axis.transform = "ifft"
                    axis.name = "angle"
        # Inverse fft
        if "ifft" in transforms:
            values = comp_ifftn(
                values, axes_list, is_real=self.is_real, axes_list=self.axes
            )
        # Prepare fft in ifft/fft case
        if save_transforms is not None:
            for i, transform in enumerate(save_transforms):
                axes_list[i].name = save_names[i]
                if transform == "fft_axis":
                    axes_list[i].transform = "fft"
                    save_transforms[i] = "fft"
                else:
                    axes_list[i].transform = transform
        # Slices along time/space axes
        values, axes_dict_other = self._extract_slices(values, axes_list)
        # fft
        if "fft" in transforms:
            values = comp_fftn(values, axes_list, is_real=self.is_real)
        # Slices along fft axes
        values = self._extract_slices_fft(values, axes_list)
        # Rebuild symmetries
        values = self._rebuild_symmetries(values, axes_list)
        # Interpolate over axis values
        values = self._interpolate(values, axes_list)
        # Apply operations such as sum, integration, derivations etc.
        values = self._apply_operations(
            values, axes_list, is_magnitude, unit=self.unit, corr_unit=corr_unit
        )
        # Conversions
        values = self._convert(values, unit, is_norm, is_squeeze, axes_list)
        # Return axes and values
        return_dict = {}
        for axis_requested in axes_list:
            if axis_requested.extension in [
                "max",
                "min",
                "sum",
                "rss",
                "mean",
                "rms",
                "integrate",
            ]:
                return_dict[axis_requested.name] = axis_requested.extension
            else:
                return_dict[axis_requested.name] = axis_requested.values
        return_dict[self.symbol] = values
        return_dict["axes_list"] = axes_list
        return_dict["axes_dict_other"] = axes_dict_other
        return return_dict
    def get_axes(self, *args):
        """Returns the list of axes.
        Parameters
        ----------
        self: Data
            a Data object
        args : list
            list of axes names
        Returns
        -------
        axes_list : list of axes (Data)
        """

        axes = self.axes

        if len(args) > 0:
            axes_list = []
            for name in args:
                for axis in axes:
                    if axis.name == name:
                        axes_list.append(axis)
        else:
            axes_list = axes

        return axes_list
    from ....Classes.Data1D import Data1D
    from ....Functions.SciDataTool import axes_dict, rev_axes_dict
    from ....Functions.SciDataTool.conversions import (
        get_unit_derivate,
        get_unit_integrate,
    )


    def get_data_along(self, *args, unit="SI", is_norm=False, axis_data=[]):
        """Returns the sliced or interpolated version of the data, using conversions and symmetries if needed.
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
        Returns
        -------
        a DataND object
        """

        if "dB" in unit:
            results = self.get_magnitude_along(
                *args, is_squeeze=False, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
        else:
            results = self.get_along(
                *args, is_squeeze=False, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
        values = results.pop(self.symbol)
        del results["axes_dict_other"]
        axes_list = results.pop("axes_list")
        Axes = []

        axes_name_new = list(results.keys())
        if "time" in axes_name_new:
            Data_type = "DataTime"
        elif "freqs" in axes_name_new:
            Data_type = "DataFreq"
        else:
            Data_type = "DataND"

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes." + Data_type, fromlist=[Data_type])
        DataClass = getattr(module, Data_type)

        for axis_name in axes_name_new:
            if not isinstance(results[axis_name], str):
                for i, axis in enumerate(self.axes):
                    if axis.name == axis_name:
                        index = i
                        name = axis.name
                        is_components = axis.is_components
                        axis_values = results[axis_name]
                        ax_unit = axis.unit
                    elif axis_name in axes_dict:
                        if axes_dict[axis_name][0] == axis.name:
                            index = i
                            name = axis_name
                            is_components = axis.is_components
                            axis_values = results[axis_name]
                            ax_unit = axes_dict[axis_name][2]
                    elif axis_name in rev_axes_dict:
                        if rev_axes_dict[axis_name][0] == axis.name:
                            index = i
                            name = axis_name
                            is_components = axis.is_components
                            axis_values = results[axis_name]
                            ax_unit = rev_axes_dict[axis_name][2]
                # Update symmetries
                if (
                    "smallestperiod" in args[index]
                    or args[index]
                    in [
                        "freqs",
                        "wavenumber",
                    ]
                    or "antiderivate" in args[index]
                    or "derivate" in args[index]
                ):
                    symmetries = self.axes[index].symmetries.copy()
                else:
                    symmetries = dict()
                Axis = Data1D(
                    name=name,
                    unit=ax_unit,
                    values=axis_values,
                    is_components=is_components,
                    normalizations=self.axes[index].normalizations.copy(),
                    symmetries=symmetries,
                ).to_linspace()
                if hasattr(self.axes[index], "sort_indices") and hasattr(
                    Axis, "sort_indices"
                ):
                    Axis.sort_indices = self.axes[index].sort_indices
                Axes.append(Axis)

        # Update unit if dB/dBA conversion
        if "dB" in unit:
            unit = unit
        else:
            # Update unit if derivation or integration
            unit = self.unit
            for axis in axes_list:
                if axis.extension in ["antiderivate", "integrate", "integrate_local"]:
                    unit = get_unit_integrate(unit, axis.corr_unit)
                elif axis.extension == "derivate":
                    unit = get_unit_derivate(unit, axis.corr_unit)

        return DataClass(
            name=self.name,
            unit=unit,
            symbol=self.symbol,
            axes=Axes,
            values=values,
            normalizations=self.normalizations.copy(),
            is_real=self.is_real,
        )
    from numpy import (
        argsort,
        negative,
        meshgrid,
    )


    def get_harmonics(
        self, N_harm, *args, unit="SI", is_norm=False, axis_data=None, is_flat=False
    ):
        """Returns the complex Fourier Transform of the field, using conversions and symmetries if needed.
        Parameters
        ----------
        self: Data
            a Data object
        N_harm: int
            Number of largest harmonics to be extracted
        args: list
            Axes names, ranges and units
        unit: str
            Unit demanded by the user ("SI" by default)
        is_norm: bool
            Boolean indicating if the field must be normalized (False by default)
        is_flat: bool
            Boolean if the output data remains flattened (for 2D cases)
        Returns
        -------
        list of 1Darray of axes values, ndarray of magnitude of FT
        """
        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args
        return_dict = self.get_magnitude_along(
            args, unit=unit, is_norm=is_norm, axis_data=axis_data
        )
        values = return_dict[self.symbol]

        # 2D case
        if "freqs" in return_dict and "wavenumber" in return_dict:
            r = return_dict["wavenumber"]
            f = return_dict["freqs"]
            # Flatten the data
            values_flat = values.flatten()
            R, F = meshgrid(r, f)
            f = F.flatten()
            r = R.flatten()
            # Get the N_harm largest peaks
            indices = argsort(negative(values_flat))
            indices = indices[:N_harm]
            values = values_flat[indices]
            f = f[indices]
            r = r[indices]
            if len(values.shape) == 2 and not is_flat:
                f.reshape((N_harm, N_harm))
                r.reshape((N_harm, N_harm))
                values.reshape((N_harm, N_harm))
            return_dict["freqs"] = f
            return_dict["wavenumber"] = r
            return_dict[self.symbol] = values

        # 1D cases
        elif "freqs" in return_dict:
            f = return_dict["freqs"]
            indices = argsort(negative(values))
            indices = indices[:N_harm]
            f = f[indices]
            values = values[indices]
            return_dict["freqs"] = f
            return_dict[self.symbol] = values
        elif "wavenumber" in return_dict:
            r = return_dict["wavenumber"]
            indices = argsort(negative(values))
            indices = indices[:N_harm]
            r = r[indices]
            values = values[indices]
            return_dict["wavenumber"] = r
            return_dict[self.symbol] = values

        return return_dict
    from numpy import add, apply_along_axis, take

    from ....Functions.SciDataTool import AxisError, NormError, UnitError
    from ....Functions.SciDataTool.conversions import convert, to_dB, to_dBA, to_noct
    from ....Functions.SciDataTool.fix_axes_order import fix_axes_order


    def get_magnitude_along(
        self,
        *args,
        unit="SI",
        is_norm=False,
        axis_data=[],
        is_squeeze=True,
        is_sum=True,
        corr_unit=None,
    ):
        """Returns the ndarray of the magnitude of the FT, using conversions and symmetries if needed.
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
        Returns
        -------
        list of 1Darray of axes values, ndarray of magnitude values
        """
        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args

        # Fix axes order
        args = fix_axes_order([axis.name for axis in self.get_axes()], args)

        # For dB/dBA conversions, first extraction with freqs axis
        if "dB" in unit and unit != self.unit and is_sum:
            new_args = list(args).copy()
            freq_name = None
            index_freq = None
            index_speed = None
            index_order = None
            args_freqs = ["freqs", "frequency", "time"]
            for i, axis in enumerate(self.axes):  # Find frequency axis
                if axis.name in args_freqs:
                    freq_name = axis.name
            if freq_name is not None:
                for i, arg in enumerate(args):
                    if freq_name in arg:
                        if "sum" in arg or "rss" in arg:
                            new_args[i] = freq_name
                            index_freq = i
                if index_freq is None:  # No sum on freqs axis -> can extract directly
                    return self.get_magnitude_along(
                        *args,
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                    )
                else:
                    data = self.get_data_along(
                        *new_args, axis_data=axis_data, unit=unit
                    )  # Extract first along freqs axis
                    return data.get_magnitude_along(
                        *[args[index_freq]],
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                        corr_unit=self.unit,
                    )  # Then sum on freqs axis
            else:  # Try speed/order
                is_match = 0
                for i, axis in enumerate(self.axes):  # Find frequency axis
                    if axis.name == "speed":
                        is_match += 1
                        arg_speed = "speed"
                    elif axis.name == "order":
                        is_match += 1
                    elif "speed" in axis.normalizations:
                        is_match += 1
                        arg_speed = axis.name + "->speed"
                if is_match == 2:
                    for i, arg in enumerate(args):
                        if "speed" in arg:
                            if arg.split("{")[0] != arg_speed:
                                new_args[i] = arg_speed
                                index_speed = i
                        elif "order" in arg:
                            if arg.split("{")[0] != "order":
                                new_args[i] = "order"
                                index_order = i
                elif is_match == 1:
                    for i, arg in enumerate(args):
                        if "speed" in arg:
                            if arg.split("{")[0] != arg_speed:
                                new_args[i] = arg_speed
                                index_speed = i
                elif unit == "dB" or "A-weight" in self.normalizations:
                    self.get_magnitude_along(
                        *args,
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                    )
                else:
                    raise AxisError(
                        "Cannot convert to " + unit + " without a frequency axis"
                    )
                if (
                    index_speed is None and index_order is None
                ):  # No sum on freqs axis -> can extract directly
                    return self.get_magnitude_along(
                        *args,
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                    )
                elif index_speed is None:  # Sum on order axis
                    if "[" in args[-1]:
                        new_args[-1] = args[-1].split("[")[0]
                    data = self.get_data_along(
                        *new_args, axis_data=axis_data, unit=unit
                    )  # Extract first along order axis
                    return data.get_magnitude_along(
                        *[arg_speed, args[index_order]] + args[2:],
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                        corr_unit=self.unit,
                    )  # Then sum on order axis
                elif index_order is None:  # Sum on speed axis
                    data = self.get_data_along(
                        *new_args, axis_data=axis_data, unit=unit
                    )  # Extract first along speed axis
                    return data.get_magnitude_along(
                        *args,
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                        corr_unit=self.unit,
                    )  # Then sum on speed axis
                else:  # Sum on speed and order axes
                    data = self.get_data_along(
                        *new_args, axis_data=axis_data, unit=unit
                    )  # Extract first along speed and order axes
                    return data.get_magnitude_along(
                        *[args[index_speed], args[index_order]],
                        axis_data=axis_data,
                        unit=unit,
                        is_squeeze=is_squeeze,
                        is_sum=False,
                        corr_unit=self.unit,
                    )  # Then sum on speed and order axes

        else:
            return_dict = self.get_along(
                *args,
                axis_data=axis_data,
                is_squeeze=is_squeeze,
                is_magnitude=True,
                corr_unit=corr_unit,
            )
            values = return_dict[self.symbol]

            # 1/nth octave band
            for axis in return_dict["axes_list"]:
                if axis.name == "freqs" or axis.corr_name == "freqs":
                    index = axis.index
                    if axis.noct is not None:
                        (values, foct) = apply_along_axis(
                            to_noct, index, values, return_dict["freqs"], noct=axis.noct
                        )
                        return_dict[axis.name] = foct
            # Convert into right unit (apart because of dBA conversion)
            if unit == self.unit or unit == "SI":
                if is_norm:
                    try:
                        values = self.normalizations["ref"].normalize(values)
                    except:
                        raise NormError("Reference value not specified for normalization")
            elif unit == "dB":
                ref_value = 1.0
                if "ref" in self.normalizations:
                    ref_value *= self.normalizations["ref"].ref
                values = to_dB(values, self.unit, ref_value)
            elif unit == "dBA":
                ref_value = 1.0
                if "ref" in self.normalizations:
                    ref_value *= self.normalizations["ref"].ref
                if "A-weight" in self.normalizations:
                    values = to_dB(values, self.unit, ref_value)
                    # Extract requested indices from A-weight
                    axes_list = return_dict["axes_list"]
                    index_list = []
                    for ii, axis in enumerate(axes_list):
                        if (
                            axis.indices is not None
                            and len(axis.indices) > 1
                            and len(axis.indices) < len(axis.values)
                        ):
                            index_list.append(ii)
                    A_weight = self.normalizations["A-weight"].vector
                    for index in index_list:
                        A_weight = take(
                            A_weight,
                            axes_list[index].indices,
                            axis=index,
                        )
                    # Flatten to apply A-weighting
                    A_weight = A_weight.ravel("C")
                    shape = values.shape
                    values = values.reshape(
                        A_weight.shape
                        + shape[len(self.normalizations["A-weight"].vector.shape) :]
                    )
                    values = apply_along_axis(add, 0, values, A_weight)
                    values = values.reshape(shape)
                elif "freqs" in return_dict.keys():
                    for axis in return_dict["axes_list"]:
                        if axis.name == "freqs" or axis.corr_name == "freqs":
                            index = axis.index
                    if return_dict["axes_list"][
                        index
                    ].corr_values is not None and return_dict["axes_list"][
                        index
                    ].unit not in [
                        "SI",
                        return_dict["axes_list"][index].corr_unit,
                    ]:
                        freqs = return_dict["axes_list"][index].corr_values
                    else:
                        freqs = return_dict["freqs"]
                    values = apply_along_axis(
                        to_dBA, index, values, freqs, self.unit, ref_value
                    )
                elif "frequency" in return_dict.keys():
                    for axis in return_dict["axes_list"]:
                        if axis.name == "frequency" or axis.corr_name == "frequency":
                            index = axis.index
                    if return_dict["axes_list"][
                        index
                    ].corr_values is not None and return_dict["axes_list"][
                        index
                    ].unit not in [
                        "SI",
                        return_dict["axes_list"][index].corr_unit,
                    ]:
                        freqs = return_dict["axes_list"][index].corr_values
                    else:
                        freqs = return_dict["frequency"]
                    values = apply_along_axis(
                        to_dBA, index, values, freqs, self.unit, ref_value
                    )
                elif "order" in return_dict:
                    freqs = self._get_freqs()
                    freqs = freqs.ravel("C")
                    shape = values.shape
                    values = values.reshape(freqs.shape + shape[2:])
                    values = apply_along_axis(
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
                values = convert(values, self.unit, unit)
            return_dict[self.symbol] = values
            return return_dict
    from numpy import angle as np_angle

    from ....Functions.SciDataTool import NormError
    from ....Functions.SciDataTool.conversions import convert


    def get_phase_along(self, *args, unit="SI", is_norm=False, axis_data=[]):
        """Returns the ndarray of the magnitude of the FT, using conversions and symmetries if needed.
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
        Returns
        -------
        list of 1Darray of axes values, ndarray of magnitude values
        """
        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args
        return_dict = self.get_along(args, axis_data=axis_data)
        values = return_dict[self.symbol]
        # Compute magnitude
        values = np_angle(values)
        # Convert into right unit (apart because of degree conversion)
        if unit == self.unit or unit == "SI":
            if is_norm:
                try:
                    values = self.normalizations["ref"].normalize(values)
                except:
                    raise NormError("Reference value not specified for normalization")
        elif unit == "°":
            values = convert(values, "rad", "°")
        elif unit in self.normalizations:
            values = self.normalizations.get(unit).normalize(values)
        else:
            values = convert(values, self.unit, unit)
        return_dict[self.symbol] = values
        return return_dict
    def has_period(self):
        """Indicates if a field has symmetries.
        Parameters
        ----------
        self: DataND
            a DataND object
        Returns
        -------
        Boolean
        """
        answer = False

        for axis in self.axes:

            if axis.symmetries != {}:
                answer = True

        return answer
    from ....Classes.Data1D import Data1D
    from ....Functions.SciDataTool.omp import comp_undersampled_axe, omp


    def orthogonal_mp(
        self, Time: Data1D, n_coefs: int = None, precompute: bool = True, dictionary=None
    ):
        """
        Execute the Orthogonal Matching Pursuit, this method returns a DataND object with the Time axe,
        self is the DataND undersampled object.

        Parameters
        ----------
        Time: The time axe on which the signals are recovered
        M: The undersampling indices, Time.values[M] is the time axe of self
        n_coefs: The number of atoms of the dictionary used to recover the signal,
        if None set to 10 % of len(M)
        dictionary: A special dictionary which is pass to the backend

        Returns
        recovered_dataND: A new dataND object composed of the recovered components
        """

        # This method should only be used for 1D or 2D field, where the
        # undersampling is in the time's direction
        nombre_axes = len(self.axes)
        assert (
            nombre_axes == 2 or nombre_axes == 1
        ), "Dimension error: {} not in {1,2}".format(nombre_axes)

        axes_name = [self.axes[i].name for i in range(nombre_axes)]
        assert "time" in axes_name, "There is no time axe"
        axes_name.remove("time")

        # Extract the axes
        if nombre_axes == 2:
            [Angle] = self.get_axes(axes_name[0])
        [Time_undersampled] = self.get_axes("time")

        M = comp_undersampled_axe(Time, Time_undersampled)

        n = len(Time.values)

        # Stack the signals into the columns of the matrix Y (n,n_targets)
        Y = self.values

        # Compute the OMP
        Y_full = omp(Y, M, n, n_coefs=n_coefs, precompute=precompute, dictionary=dictionary)

        # Build the DataND object
        if nombre_axes == 1:
            recovered_dataND = type(self)(
                name=self.name,
                symbol=self.symbol,
                unit=self.unit,
                values=Y_full,
                axes=[Time],
                is_real=self.is_real,
            )
        if nombre_axes == 2:
            recovered_dataND = type(self)(
                name=self.name,
                symbol=self.symbol,
                unit=self.unit,
                axes=[Time, Angle],
                values=Y_full,
                is_real=self.is_real,
            )

        return recovered_dataND
