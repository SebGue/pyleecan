    import numpy as np

    from ....Functions.Load.import_class import import_class


    def change_periodicity(
        self, per_a_new, per_t_new, is_aper_a_new=None, is_aper_t_new=False
    ):
        """Change (anti-)periodicities of vectorfield given input periodicities before changing referential

        Parameters
        ----------
        self : VectorField
            A VectorField object
        per_a_new : int
            New number of space periodicities of the machine over 2*pi
        per_t_new : int
            New number of time periodicities of the machine over time period (p/felec by default if Nrev is None) in static or rotating referential
        is_aper_a_new : bool
            True if spatial anti-periodicity in requested for new vectorfield
        is_aper_t_new : bool
            True if time anti-periodicity in requested for new vectorfield

        Returns
        -------
        vf_new : VectorField
            Vectorfield converted with new periodicities
        """

        DataLinspace = import_class("pyleecan.Classes", "DataLinspace")
        DataPattern = import_class("pyleecan.Classes", "DataPattern")

        # Get axes list in original VectorField
        # Assumes axes are the following: time, angle, z and z is DataPattern or radius
        axes_list = self.get_axes()

        # Get replicating number for time axis
        per_t, is_aper_t = axes_list[0].get_periodicity()
        per_t = int(per_t / 2) if is_aper_t else per_t
        Nrep_t = int(per_t / per_t_new)
        Nt = Nrep_t * axes_list[0].get_length(
            is_oneperiod=Nrep_t > 1 or (Nrep_t == 1 and not is_aper_t_new),
            is_antiperiod=Nrep_t == 1 and is_aper_t_new,
        )

        # Get replicating number for angle axis
        per_a, is_aper_a = axes_list[1].get_periodicity()
        if is_aper_a_new is None:
            is_aper_a_new = is_aper_a
        per_a = int(per_a / 2) if is_aper_a else per_a
        Nrep_a = int(per_a / per_a_new)
        Na = Nrep_a * axes_list[1].get_length(
            is_oneperiod=Nrep_a > 1 or (Nrep_a == 1 and not is_aper_a_new),
            is_antiperiod=Nrep_a == 1 and is_aper_a_new,
        )

        if Nrep_t == 1 and Nrep_a == 1:
            # Return VectorField as it is
            return self.copy()

        # Init periodicity changed VectorField
        vf_new = type(self)(name=self.name, symbol=self.symbol, components=dict())

        # Keep time anti-periodicity if it exists
        if Nrep_t == 1 and is_aper_t_new:
            time_arg = "time[smallestperiod]"
        else:
            time_arg = "time[oneperiod]"

        # Keep spatial anti-periodicity if it exists
        if Nrep_a == 1 and is_aper_a_new:
            angle_arg = "angle[smallestperiod]"
        else:
            angle_arg = "angle[oneperiod]"

        # Get argument list for call to get_rphiz_along on one time and space period
        arg_list = [time_arg, angle_arg]
        if isinstance(self.get_axes()[-1], DataPattern):
            arg_list.append("z[smallestpattern]")
        else:
            arg_list.append(self.get_axes()[-1].name)

        # Get axes values on requested axes
        result = self.get_rphiz_along(*arg_list, is_squeeze=False)
        axes_list_new = list()
        for axis in axes_list:
            axis_new = axis.copy()
            # Change time periodicity
            if Nrep_t > 1 and axis.name == "time":
                axis_new.symmetries = {"period": per_t_new}
                time_full = result["time"]
                if isinstance(axis_new, DataLinspace):
                    if axis.include_endpoint:
                        t_final = time_full[-1] + time_full[1] - time_full[0]
                    else:
                        t_final = axis.final
                    axis_new.number = Nt
                    axis_new.final = Nrep_t * t_final
                    axis_new.include_endpoint = False
                else:
                    t_final = time_full[-1] + time_full[1] - time_full[0]
                    for k in range(1, Nrep_t):
                        time_full = np.append(time_full, result["time"] + k * t_final)
                    axis_new.values = time_full
            # Change angle periodicity
            if Nrep_a > 1 and axis.name == "angle":
                axis_new.symmetries = {"period": per_a_new}
                angle_full = result["angle"]
                if isinstance(axis_new, DataLinspace):
                    if axis.include_endpoint:
                        a_final = angle_full[-1] + angle_full[1] - angle_full[0]
                    else:
                        a_final = axis.final
                    axis_new.number = Na
                    axis_new.final = Nrep_a * a_final
                    axis_new.include_endpoint = False
                else:
                    a_final = angle_full[-1] + angle_full[1] - angle_full[0]
                    for k in range(1, Nrep_a):
                        angle_full = np.append(angle_full, result["angle"] + k * a_final)
                    axis_new.values = angle_full

            axes_list_new.append(axis_new)

        # Replicate values by the number of repetitions
        for comp, data in self.components.items():
            # Duplicate values
            if Nrep_t > 1 and Nrep_a > 1:
                val_new = np.tile(result[comp], (Nrep_t, Nrep_a, 1))
            elif Nrep_t > 1:
                val_new = np.tile(result[comp], (Nrep_t, 1, 1))
            elif Nrep_a > 1:
                val_new = np.tile(result[comp], (1, Nrep_a, 1))

            # Create new data object with updated periodicities
            data_new = type(data)(
                name=data.name,
                symbol=data.symbol,
                unit=data.unit,
                axes=axes_list_new,
                values=val_new,
                normalizations=data.normalizations.copy(),
                is_real=data.is_real,
            )

            # Store reduced periodicity data in VectorField
            vf_new.components[comp] = data_new

        return vf_new
    import numpy as np


    def change_referential(
        self, rotation_speed, is_waveform, atol=1e-9, sym_t_new=dict(), atol_freq=1e-6
    ):
        """Change referential of vectorfield given input rotation speed (algebric to include rotation direction)

        Parameters
        ----------
        self : VectorField
            A VectorField object
        rotation_speed : float
            rotation speed [rpm]
        is_waveform: bool
            True to perform referential change in waveform domain (time/space) otherwise perform it in spectral domain (freqs/wavenumber)
        atol: float
            Absolute tolerance under which amplitudes are assumed to be 0
        sym_t_new: dict
            Dict of symmetries in new referential
        atol_freq: float
            Absolute tolerance under which frequencies are assumed to be equal

        Returns
        -------
        vf_new : VectorField
            Vectorfield converted in new referential
        """

        # Init referential changed VectorField
        vf_new = type(self)(name=self.name, symbol=self.symbol, components=dict())

        # Loop on components to convert them to new referential
        axes_list_change = list()
        arg_list = list()
        freqs_new = np.array([])
        I1 = np.array([])
        Irf_un = np.array([])
        Imask = np.array([])
        ta_in = tuple()
        ta_out = tuple()
        for comp, data in self.components.items():

            # Change referential
            (
                data_new,
                axes_list_change,
                arg_list,
                freqs_new,
                I1,
                Irf_un,
                ta_in,
                ta_out,
            ) = data.change_referential(
                rotation_speed,
                is_waveform,
                atol=0,
                axes_list_change=axes_list_change,
                arg_list=arg_list,
                freqs_new=freqs_new,
                I1=I1,
                Irf_un=Irf_un,
                sym_t_new=sym_t_new,
                ta_in=ta_in,
                ta_out=ta_out,
                atol_freq=atol_freq,
            )

            # Filter harmonics that are below input absolute tolerance
            if atol > 0 and not is_waveform:

                # Copy axis not to change axis in axes_list_change
                data_new.axes = [axis.copy() for axis in data_new.axes]

                # Filter harmonics that are below input absolute tolerance
                if Imask.size == 0:
                    val = np.abs(data_new.values)
                    val_max = np.max(val)
                    while val.ndim > 1:
                        val = np.sum(val, axis=-1)
                    Imask = val > val_max * atol
                data_new.axes[0].values = data_new.axes[0].values[Imask]
                data_new.values = data_new.values[Imask, ...]

            # Store referential changed data in VectorField
            vf_new.components[comp] = data_new

        return vf_new
    import numpy as np


    def filter_spectral_leakage(self, freqs_th):
        """Filter spectral leakage from a SciDataTool VectorField object

        Parameters
        ----------
        self : VectorField
            a VectorField object to be filtered
        freqs_th : ndarray
            theoretical frequencies

        Returns
        -------
        vf_filt : VectorField
            Filtered vectorfield

        """

        # Init filtered VectorField
        vf_filt = type(self)(name=self.name, symbol=self.symbol, components=dict())

        axes_list = list()
        arg_list = list()
        Wmatf = np.array([])
        If = np.array([])
        for comp, data in self.components.items():
            # Filter components by components
            (
                data_filt,
                axes_list,
                arg_list,
                Wmatf,
                If,
                freqs_th,
            ) = data.filter_spectral_leakage(
                freqs_th, axes_list, arg_list, Wmatf, If, is_return_calc_data=True
            )
            # Store filtered data in VectorField
            vf_filt.components[comp] = data_filt

        return vf_filt
    def freq_to_time(self):
        """Performs the Fourier Transform and stores the resulting field in a VectorField of DataTime objects.
        Parameters
        ----------
        self : VectorField
            a VectorField object
        Returns
        -------
        a VectorField object
        """

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.VectorField", fromlist=["VectorField"])
        VectorField = module.VectorField

        comp_dict = dict()
        for key, comp in self.components.items():
            comp_dict[key] = comp.freq_to_time()

        return VectorField(name=self.name, symbol=self.symbol, components=comp_dict)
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

        axes = self.components[list(self.components.keys())[0]].axes

        if len(args) > 0:
            axes_list = []
            for name in args:
                for axis in axes:
                    if axis.name == name:
                        axes_list.append(axis)
        else:
            axes_list = axes

        return axes_list
    from numpy import zeros

    from ....Functions.SciDataTool import AxisError
    from ....Functions.SciDataTool.conversions import cart2pol


    def get_harm_rphiz_along(self, N_harm, *args, unit="SI", is_norm=False, axis_data=[]):
        """Returns the list of the cylindrical (r,phi,z) components of the field, using conversions and symmetries if needed.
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

        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args

        if "comp_x" in self.components.keys() and "comp_y" in self.components.keys():
            # Extract first along whole "angle" axis
            new_args = [arg for arg in args]
            string = [s for s in args if "angle" in s]
            if string != []:
                new_args[args.index(string[0])] = "angle"
            else:
                new_args.extend(["angle"])
            Datax = self.components["comp_x"].get_data_along(
                *new_args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            Datay = self.components["comp_y"].get_data_along(
                *new_args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_x = Datax.values
            field_y = Datay.values
            shape = field_x.shape
            phi = Datax.get_axes("angle")[0].get_values()
            # Convert to cylindrical coordinates
            (field_r, field_t) = cart2pol(field_x, field_y, phi)
            # Extract second time with true args
            if "angle" not in args:
                Datax.values = field_r
                Datay.values = field_t
                self.components["radial"] = Datax
                self.components["tangential"] = Datay
                resultr = self.components["radial"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_r = resultr[self.components["radial"].symbol]
                resultt = self.components["tangential"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_t = resultt[self.components["tangential"].symbol]
                # Delete temporary Data objects
                del self.components["radial"]
                del self.components["tangential"]
            else:
                # Need return dict to initialize results
                resultr = self.components["comp_x"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
            # Add axial component
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resultr)
            del return_dict[self.components["comp_x"].symbol]

        elif "tangential" in self.components.keys():
            resultphi = self.components["tangential"].get_harmonics(
                N_harm, args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_t = resultphi[self.components["tangential"].symbol]
            shape = field_t.shape
            if "radial" in self.components.keys():
                resultr = self.components["radial"].get_harmonics(
                    N_harm, args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_r = resultphi[self.components["radial"].symbol]
            else:
                field_r = zeros(shape)
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_harmonics(
                    N_harm, args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_harmonics(
                    N_harm, args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resultphi)
            del return_dict[self.components["tangential"].symbol]

        elif "axial" in self.components.keys():
            resultz = self.components["axial"].get_harmonics(
                N_harm, args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_z = resultz[self.components["axial"].symbol]
            shape = field_z.shape
            field_r = zeros(shape)
            field_t = zeros(shape)
            return_dict = dict(resultz)
            del return_dict[self.components["axial"].symbol]

        elif "comp_z" in self.components.keys():
            resultz = self.components["z"].get_harmonics(
                N_harm, args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_z = resultz[self.components["comp_z"].symbol]
            shape = field_z.shape
            field_r = zeros(shape)
            field_t = zeros(shape)
            return_dict = resultz
            del return_dict[self.components["comp_z"].symbol]

        else:
            raise AxisError(
                "Vector_field object is empty (should contain at least radial, tangential, axial, comp_x, comp_y or comp_z"
            )

        return_dict["radial"] = field_r
        return_dict["tangential"] = field_t
        return_dict["axial"] = field_z

        return return_dict
    from numpy import zeros

    from ....Functions.SciDataTool import AxisError


    def get_harm_xyz_along(self, N_harm, *args, unit="SI", is_norm=False, axis_data=[]):
        """Returns the list of the cartesian (x,y,z) components of the field, using conversions and symmetries if needed.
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

        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args

        if "radial" in self.components.keys() and "tangential" in self.components.keys():
            # Extract first along whole "angle" axis
            new_args = [arg for arg in args]
            string = [s for s in args if "angle" in s]
            if string != []:
                new_args[args.index(string[0])] = "angle"
            else:
                new_args.extend(["angle"])
            Datar = self.components["radial"].get_data_along(
                *new_args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            Dataphi = self.components["tangential"].get_data_along(
                *new_args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_r = Datar.values
            field_c = Dataphi.values
            shape = field_r.shape
            phi = Datar.get_axes("angle")[0].get_values()
            # Convert to cylindrical coordinates
            (field_x, field_y) = pol2cart(field_r, field_c, phi)
            # Extract second time with true args
            if "angle" not in args:
                Datar.values = field_x
                Dataphi.values = field_y
                self.components["comp_x"] = Datar
                self.components["comp_y"] = Dataphi
                resultx = self.components["comp_x"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_x = resultx[self.components["comp_x"].symbol]
                resulty = self.components["comp_y"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_y = resulty[self.components["comp_y"].symbol]
                # Delete temporary Data objects
                del self.components["comp_x"]
                del self.components["comp_y"]
            else:
                # Need return dict to initialize results
                resultx = self.components["radial"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
            # Add axial component
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            # Build return dict
            return_dict = dict(resultx)
            del return_dict[self.components["radial"].symbol]

        elif "comp_x" in self.components.keys():
            resultx = self.components["comp_x"].get_harmonics(
                N_harm,
                args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_x = resultx[self.components["comp_x"].symbol]
            shape = field_x.shape
            if "comp_y" in self.components.keys():
                resulty = self.components["comp_y"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_y = resulty[self.components["comp_y"].symbol]
            else:
                field_y = zeros(shape)
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resultx)
            del return_dict[self.components["comp_x"].symbol]

        elif "comp_y" in self.components.keys():
            resulty = self.components["comp_y"].get_harmonics(
                N_harm,
                args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_y = resulty[self.components["comp_y"].symbol]
            shape = field_y.shape
            if "comp_x" in self.components.keys():
                resultx = self.components["comp_x"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_x = resultx[self.components["comp_x"].symbol]
            else:
                field_x = zeros(shape)
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_harmonics(
                    N_harm,
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resulty)
            del return_dict[self.components["comp_y"].symbol]

        elif "axial" in self.components.keys():
            resultz = self.components["axial"].get_harmonics(
                N_harm,
                args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_z = resultz[self.components["axial"].symbol]
            shape = field_z.shape
            field_x = zeros(shape)
            field_y = zeros(shape)
            return_dict = dict(resultz)
            del return_dict[self.components["axial"].symbol]

        elif "comp_z" in self.components.keys():
            resultz = self.components["comp_z"].get_harmonics(
                N_harm,
                args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_z = resultz[self.components["comp_z"].symbol]
            shape = field_z.shape
            field_x = zeros(shape)
            field_y = zeros(shape)
            return_dict = resultz
            del return_dict[self.components["comp_z"].symbol]

        else:
            raise AxisError(
                "Vector_field object is empty (should contain at least radial, tangential, axial, comp_x, comp_y or comp_z"
            )

        return_dict["comp_x"] = field_x
        return_dict["comp_y"] = field_y
        return_dict["comp_z"] = field_z

        return return_dict
    from numpy import zeros

    from ....Functions.SciDataTool import AxisError
    from ....Functions.SciDataTool.conversions import cart2pol


    def get_mag_rphiz_along(self, *args, unit="SI", is_norm=False, axis_data=[]):
        """Returns the list of the cylindrical (r,phi,z) components of the field, using conversions and symmetries if needed.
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

        if len(args) == 1 and type(args[0]) == tuple:
            args = args[0]  # if called from another script with *args

        if "comp_x" in self.components.keys() and "comp_y" in self.components.keys():
            # Extract first along whole "angle" axis
            new_args = [arg for arg in args]
            string = [s for s in args if "angle" in s]
            if string != []:
                new_args[args.index(string[0])] = "angle"
            else:
                new_args.extend(["angle"])
            Datax = self.components["comp_x"].get_data_along(
                *new_args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            Datay = self.components["comp_y"].get_data_along(
                *new_args,
                unit=unit,
                is_norm=is_norm,
                axis_data=axis_data,
            )
            field_x = Datax.values
            field_y = Datay.values
            shape = field_x.shape
            phi = Datax.get_axes("angle")[0].get_values()
            # Convert to cylindrical coordinates
            (field_r, field_t) = cart2pol(field_x, field_y, phi)
            # Extract second time with true args
            if "angle" not in args:
                Datax.values = field_r
                Datay.values = field_t
                self.components["radial"] = Datax
                self.components["tangential"] = Datay
                resultr = self.components["radial"].get_magnitude_along(
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_r = resultr[self.components["radial"].symbol]
                resultt = self.components["tangential"].get_magnitude_along(
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_t = resultt[self.components["tangential"].symbol]
                # Delete temporary Data objects
                del self.components["radial"]
                del self.components["tangential"]
            else:
                # Need return dict to initialize results
                resultr = self.components["comp_x"].get_magnitude_along(
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
            # Add axial component
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_magnitude_along(
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_magnitude_along(
                    args,
                    unit=unit,
                    is_norm=is_norm,
                    axis_data=axis_data,
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resultr)
            del return_dict[self.components["comp_x"].symbol]

        elif "radial" in self.components.keys():
            resultr = self.components["radial"].get_magnitude_along(
                args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_r = resultr[self.components["radial"].symbol]
            shape = field_r.shape
            if "tangential" in self.components.keys():
                resultphi = self.components["tangential"].get_magnitude_along(
                    args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_t = resultphi[self.components["tangential"].symbol]
            else:
                field_t = zeros(shape)
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_magnitude_along(
                    args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_magnitude_along(
                    args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resultr)
            del return_dict[self.components["radial"].symbol]

        elif "tangential" in self.components.keys():
            resultphi = self.components["tangential"].get_magnitude_along(
                args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_t = resultphi[self.components["tangential"].symbol]
            shape = field_t.shape
            if "radial" in self.components.keys():
                resultr = self.components["radial"].get_magnitude_along(
                    args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_r = resultphi[self.components["radial"].symbol]
            else:
                field_r = zeros(shape)
            if "axial" in self.components.keys():
                resultz = self.components["axial"].get_magnitude_along(
                    args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_z = resultz[self.components["axial"].symbol]
            elif "comp_z" in self.components.keys():
                resultz = self.components["comp_z"].get_magnitude_along(
                    args, unit=unit, is_norm=is_norm, axis_data=axis_data
                )
                field_z = resultz[self.components["comp_z"].symbol]
            else:
                field_z = zeros(shape)
            return_dict = dict(resultphi)
            del return_dict[self.components["tangential"].symbol]

        elif "axial" in self.components.keys():
            resultz = self.components["axial"].get_magnitude_along(
                args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_z = resultz[self.components["axial"].symbol]
            shape = field_z.shape
            field_r = zeros(shape)
            field_t = zeros(shape)
            return_dict = dict(resultz)
            del return_dict[self.components["axial"].symbol]

        elif "comp_z" in self.components.keys():
            resultz = self.components["comp_z"].get_magnitude_along(
                args, unit=unit, is_norm=is_norm, axis_data=axis_data
            )
            field_z = resultz[self.components["comp_z"].symbol]
            shape = field_z.shape
            field_r = zeros(shape)
            field_t = zeros(shape)
            return_dict = resultz
            del return_dict[self.components["comp_z"].symbol]

        else:
            raise AxisError(
                "Vector_field object is empty (should contain at least radial, tangential, axial, comp_x, comp_y or comp_z"
            )

        return_dict["radial"] = field_r
        return_dict["tangential"] = field_t
        return_dict["axial"] = field_z

        return return_dict
