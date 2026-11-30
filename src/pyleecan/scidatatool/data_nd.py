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
