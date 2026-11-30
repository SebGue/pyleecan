    def comp_axes(self, output):
        """Compute the axes required in any Magnetics module

        Parameters
        ----------
        self : Magnetic
            a Magnetic object
        output : Output
            an Output object (to update)

        Returns
        -------
        axes_dict: {Data}
            Dict containing Time and Angle axes including (anti-)periodicties used in any Magnetics module

        """

        # Get geometry output
        outgeo = output.geo

        # Get axis dict from OutGeo
        axes_dict_geo = outgeo.axes_dict

        # Add periodicities to time and angle axes
        axes_dict = output.simu.input.comp_axes(
            axes_list=["time", "angle"],
            axes_dict_in=axes_dict_geo,
            is_periodicity_a=self.is_periodicity_a,
            is_periodicity_t=self.is_periodicity_t,
            is_periodicity_rotor=self.is_periodicity_rotor,
        )

        # Check Time periodicities regarding Magnetics model input
        per_t0, is_antiper_t0 = axes_dict["time"].get_periodicity()
        is_periodicity_t0 = per_t0 > 1 or is_antiper_t0
        if not is_periodicity_t0 and self.is_periodicity_t:
            # Remove time periodicity in Magnetic model
            self.is_periodicity_t = False
            if outgeo.per_t_S != 1:
                Nt_tot = axes_dict["time"].get_length(is_oneperiod=False)
                per_t_S = outgeo.per_t_S
                if outgeo.is_antiper_t_S:
                    per_t_S *= 2
                self.get_logger().warning(
                    "In Magnetic model, Nt_tot="
                    + str(Nt_tot)
                    + " is not divisible by the machine time periodicity ("
                    + str(per_t_S)
                    + "). Time periodicity removed"
                )

        # Change Time periodicity in case meshsolution is requested
        # and rotor time periodicity is not the same as stator time periodicity
        if self.is_get_meshsolution:

            Time = axes_dict["time"]

            # Adjust time periodicity if it is requested but stator and rotor time periodicities don't match
            if self.is_periodicity_t:

                Time_S = Time.copy()  # Time axis in stator frame
                Time_R = Time.copy()  # Time axis in rotor frame
                # Get time periodicity in stator and rotor frames
                pert_S, is_apert_S, pert_R, _ = output.simu.machine.comp_periodicity_time()

                # If there is the same time periodicity for stator and rotor, anti-periodicity in stator frame and anti-periodicity in Time axis
                if pert_S == pert_R and is_apert_S and "antiperiod" in Time.symmetries:
                    # Anti-periodicity in stator frame become periodicity in rotor frame (there is no anti-periodicity in rotor frame)
                    Time_R.symmetries = {"period": Time.symmetries["antiperiod"]}
                else:
                    # Change stator to rotor periodicity
                    Time_R = Time_S.get_axis_periodic(Nper=pert_R, is_aper=False)
                    Time = Time_R.copy()
                    self.get_logger().debug(
                        f"""In {self.__class__.__name__ }, calculating magnetic mesh quantities in stator and rotor frames (is_get_meshsolution=True) : 
                setting time periodicity from stator frame (period={pert_S}, is_antiper={str(is_apert_S)}) to rotor frame (period={pert_R}, is_antiper=False)"""
                    )

                # Store time axes for both stator and rotor frame
                axes_dict["time"] = Time
                axes_dict["time_S"] = Time_S
                axes_dict["time_R"] = Time_R

        # Check Angle periodicities regarding Magnetics model input
        per_a0, is_antiper_a0 = axes_dict["angle"].get_periodicity()
        is_periodicity_a0 = per_a0 > 1 or is_antiper_a0
        if not is_periodicity_a0 and self.is_periodicity_a:
            # Remove time periodicity in Magnetic model
            self.is_periodicity_a = False
            if outgeo.per_a != 1:
                Na_tot = axes_dict["angle"].get_length(is_oneperiod=False)
                per_a = outgeo.per_a
                if outgeo.is_antiper_a:
                    per_a *= 2
                self.get_logger().warning(
                    "In Magnetic model, Na_tot="
                    + str(Na_tot)
                    + " is not divisible by the machine angular periodicity ("
                    + str(per_a)
                    + "). Angular periodicity removed"
                )

        # Compute slice axis
        Slice = self.Slice_enforced.get_data()

        # Add slice axis
        axes_dict["z"] = Slice

        # Add Time axis on which to calculate torque
        if self.is_get_meshsolution and self.is_periodicity_t:
            # Copy from stator referential Time axis
            Time_Tem = axes_dict["time_S"].copy()
        else:
            # Copy from standard Time axis
            Time_Tem = axes_dict["time"].copy()

        # Remove anti-periodicity if any
        if "antiperiod" in Time_Tem.symmetries:
            Time_Tem.symmetries["period"] = Time_Tem.symmetries.pop("antiperiod")

        # Store in axis dict
        axes_dict["time_Tem"] = Time_Tem

        return axes_dict
    from numpy import transpose


    def comp_I_mag(self, output, Time):
        """Compute the currents on both stator and rotor laminations for given Magnetics time axis
        Phase currents are divided by the number of parallel circuits per pole and per phase to account
        for actual current in slot conductors

        Parameters
        ----------
        self : Magnetics
            an Magnetics object
        output: Output
            An Output object
        Time : Data
            Time vector on which to interpolate currents stored in OutElec

        Returns
        -------
        Is_val: ndarray
            Stator current matrix accounting for magnetic periodicities [qs_pera,len(time)]
        Ir_val: ndarray
            Rotor current matrix accounting for magnetic periodicities [qr_pera,len(time)]
        """

        logger = self.get_logger()

        # Extract time vector
        time = Time.get_values(is_smallestperiod=True)

        # Get laminations
        stator = output.simu.machine.stator
        rotor = output.simu.machine.rotor

        # Get stator current from electrical output
        if (
            self.is_mmfs
            and hasattr(stator, "winding")
            and stator.winding is not None
            and stator.winding.conductor is not None
        ):
            # Get Data object on magnetic Time axis
            Is = output.elec.get_Is(Time=Time)

            # Get the number of parallel circuit per phase of winding
            if hasattr(stator.winding, "Npcp") and stator.winding.Npcp is not None:
                Npcp = stator.winding.Npcp
            else:
                logger.warning("Enforcing Npcp=1 at stator side")
                Npcp = 1

            # Interpolate stator currents on input time vector
            Is_val = transpose(
                Is.get_along(
                    "time=axis_data",
                    "phase",
                    axis_data={"time": time},
                    is_squeeze=False,
                )[Is.symbol]
                / Npcp
            )

        else:
            Is_val = None

        # Get rotor current from electrical output
        if (
            self.is_mmfr
            and output.elec.Ir is not None
            and hasattr(rotor, "winding")
            and rotor.winding is not None
            and rotor.winding.conductor is not None
        ):
            # Get Data object
            Ir = output.elec.Ir

            # Get the number of parallel circuit per phase of winding
            if hasattr(rotor.winding, "Npcp") and rotor.winding.Npcp is not None:
                Npcp = rotor.winding.Npcp
            else:
                logger.warning("Enforcing Npcp=1 at rotor side")
                Npcp = 1

            if len(Ir.get_axes("phase")[0].symmetries) > 0 and self.is_periodicity_a:
                str_phase = "phase[oneperiod]"
            else:
                str_phase = "phase"

            # Interpolate stator currents on input time vector
            Ir_val = transpose(
                Ir.get_along(
                    "time=axis_data",
                    str_phase,
                    axis_data={"time": time},
                    is_squeeze=False,
                )[Ir.symbol]
                / Npcp
            )

        else:
            Ir_val = None

        return Is_val, Ir_val
    from numpy import interp, zeros

    from ....Classes.SliceModel import SliceModel


    def get_slice_model(self):
        """Compute the slice axis required in any Magnetics module

        Parameters
        ----------
        self : SliceModel
            a SliceModel object

        Returns
        -------
        Slice: DataPattern
            Slice axis

        """

        if self.Slice_enforced is None:
            machine = self.parent.machine

            # Rotor length
            L = machine.rotor.L1

            # Check rotor skew
            rotor_skew = machine.rotor.skew
            is_rotor_skew = rotor_skew is not None

            # Enforce slice model depending on rotor skew
            slice_model = SliceModel(L=L)

            if not is_rotor_skew:
                # Single slice model
                Nslices = 2
                z_list = [-0.5 * L, 0.5 * L]
                is_step = True
                angle_rotor = zeros(Nslices)

            elif is_rotor_skew:
                # Slice model is given by skew slices
                if rotor_skew.type_skew == "linear" and not rotor_skew.is_step:
                    if self.Nslices_enforced is None:
                        Nslices = 5
                        self.get_logger().debug(
                            "Enforce Nslices_enforced = " + str(Nslices)
                        )
                    else:
                        Nslices = self.Nslices_enforced
                    if self.type_distribution_enforced is None:
                        type_distribution = "uniform"
                        self.get_logger().debug(
                            "Enforce type_distribution_enforced = " + type_distribution
                        )

                    else:
                        type_distribution = self.type_distribution_enforced

                    # Calculating rotor skew pattern
                    angle_skew, z_skew = rotor_skew.comp_pattern()
                    # Calculating requested slice distribution
                    slice_model.Nslices = Nslices
                    slice_model.type_distribution = type_distribution
                    z_norm = slice_model.get_distribution()
                    z_list = [z * L for z in z_norm]
                    # Interpolating rotor skew angle given new slice distribution
                    angle_rotor = interp(z_list, z_skew, angle_skew)

                else:
                    if self.Nslices_enforced is not None:
                        self.get_logger().info(
                            "Nslice_enforced is defined but rotor is stepped-skew, set mag.slice_model.Nslices = "
                            + str(rotor_skew.Nstep)
                        )
                    angle_rotor, z_list = rotor_skew.comp_pattern()
                    Nslices = len(z_list)
                is_step = rotor_skew.is_step

            # Store values in slice model
            slice_model.z_list = z_list
            slice_model.Nslices = Nslices
            slice_model.angle_rotor = angle_rotor
            slice_model.angle_stator = zeros(Nslices)
            slice_model.is_step = is_step
            slice_model.is_skew = is_rotor_skew

            self.Slice_enforced = slice_model

        return self.Slice_enforced
    from numpy import iscomplexobj, ndarray, zeros

    from ....Classes.MeshSolution import MeshSolution
    from ....Methods.Simulation.Input import InputError


    def run(self):
        """Run the Magnetics module"""
        if self.parent is None:
            raise InputError("The Magnetic object must be in a Simulation object to run")
        if self.parent.parent is None:
            raise InputError("The Simulation object must be in an Output object to run")
        self.get_logger().info("Starting Magnetic module")
        self.get_logger().debug("Using " + self.__class__.__name__ + " object")

        output = self.parent.parent

        # Get slice model and store it in output
        slice_model = self.get_slice_model()
        output.mag.Slice = slice_model

        # Compute and store time and angle axes from elec output
        # and returns additional axes in axes_dict
        axes_dict = self.comp_axes(output)

        # Get z axis
        Slice_axis = axes_dict["z"]
        unique_indices = Slice_axis.unique_indices

        # Get stator and rotor currents if requested
        if "time" in axes_dict:
            Is_val, Ir_val = self.comp_I_mag(output, Time=axes_dict["time"])
        else:
            Is_val, Ir_val = None, None

        # First iteration to check dimensions
        # Assign stator and rotor angle shifts
        self.angle_stator_shift = float(slice_model.angle_stator[unique_indices[0]])
        self.angle_rotor_shift = float(slice_model.angle_rotor[unique_indices[0]])

        # Calculate airgap flux
        Nslices = len(unique_indices)
        if Nslices > 1:
            self.get_logger().info("Solving slice 1 / " + str(Nslices))
        out_dict = self.comp_flux_airgap(output, axes_dict, Is_val=Is_val, Ir_val=Ir_val)

        is_loop = True

        if Nslices == 1:
            is_loop = False
            is_resize = True
            for key in ["B_{rad}", "B_{circ}", "B_{ax}", "Tem"]:
                if key in out_dict:
                    if len(out_dict[key].shape) == 3:
                        is_resize = False
                        break
            if is_resize:
                for key in out_dict:
                    if isinstance(out_dict[key], ndarray):
                        out_dict[key] = out_dict[key][..., None]
                    elif key == "Phi_wind":
                        for phi_key in out_dict[key]:
                            if len(out_dict[key][phi_key]) != 3:
                                out_dict[key][phi_key] = out_dict[key][phi_key][..., None]
        else:
            for key in ["B_{rad}", "B_{circ}", "B_{ax}", "Tem", "Phi_wind"]:
                if key in out_dict:
                    if key == "Phi_wind":
                        # Take first value in Phi_wind dict
                        val = list(out_dict[key].values())[0]
                    else:
                        val = out_dict[key]
                    if len(val.shape) == 3:
                        if val.shape[2] > 1:
                            # Flux is already 3D -> no loop
                            is_loop = False
            if not is_loop:
                for ii in range(Nslices)[1:]:
                    self.get_logger().info(
                        "Solving slice " + str(ii + 1) + " / " + str(Nslices)
                    )

        if is_loop:
            for key in out_dict:
                if isinstance(out_dict[key], ndarray):
                    field = out_dict[key].copy()
                    if iscomplexobj(field):
                        dtype = complex
                    else:
                        dtype = float
                    out_dict[key] = zeros(
                        tuple([s for s in field.shape] + [Nslices]), dtype=dtype
                    )
                    out_dict[key][..., 0] = field
                elif isinstance(out_dict[key], dict):
                    for key2 in out_dict[key]:
                        if isinstance(out_dict[key][key2], ndarray):
                            if iscomplexobj(out_dict[key][key2]):
                                dtype = complex
                            else:
                                dtype = float
                            field = out_dict[key][key2].copy()
                            out_dict[key][key2] = zeros(
                                tuple([s for s in field.shape] + [Nslices]), dtype=dtype
                            )
                            out_dict[key][key2][..., 0] = field

            # Loop over other slices
            for ii, index in enumerate(unique_indices[1:]):
                self.get_logger().info(
                    "Solving slice " + str(ii + 2) + " / " + str(Nslices)
                )
                # Assign stator and rotor angle shifts
                self.angle_stator_shift = float(slice_model.angle_stator[index])
                self.angle_rotor_shift = float(slice_model.angle_rotor[index])

                # Calculate airgap flux
                out_dict_index = self.comp_flux_airgap(
                    output,
                    axes_dict,
                    Is_val=Is_val,
                    Ir_val=Ir_val,
                )

                # Store in out_dict matrices
                for key in out_dict_index:
                    if isinstance(out_dict_index[key], ndarray):
                        out_dict[key][..., ii + 1] = out_dict_index[key]
                    elif isinstance(out_dict[key], dict):
                        for key2 in out_dict[key]:
                            out_dict[key][key2][..., ii + 1] = out_dict_index[key][key2]
                    elif isinstance(out_dict[key], MeshSolution):
                        out_dict[key] = self.build_MS_sliced(
                            out_dict[key], out_dict_index[key], axes_dict, Nslices, ii + 2
                        )
                    else:
                        # TODO store other outputs in lists
                        out_dict[key] = out_dict_index[key]

        if self.is_get_meshsolution and self.is_periodicity_t and "time_S" in axes_dict:
            # Revert time axis to stator referential
            axes_dict["time"] = axes_dict["time_S"].copy()

        # Store magnetic quantities contained in out_dict in OutMag, as Data object if necessary
        output.mag.store(out_dict, axes_dict)
        output.mag.comp_power()
