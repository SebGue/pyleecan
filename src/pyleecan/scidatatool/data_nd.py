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
