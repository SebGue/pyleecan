    from numpy import array, cumsum, pi, roll, unique

    from .....Classes.Norm_affine import Norm_affine
    from .....Classes.Norm_vector import Norm_vector


    def comp_angle_rotor(self, Time):
        """Computes the angular position of the rotor as a function of time and set it as normalization
        (should not happen since angle_rotor is already added in Time normalizations in Input.comp_axis_time)

        Parameters
        ----------
        self : Output
            an Output object
        Time : Data
            a time axis (SciDataTool Data object)
        rot_dir: int
            Rotor rotating direction (by default -1: clockwise)

        Returns
        -------
        angle_rotor: ndarray
            angular position of the rotor as a function of time (vector) [rad]

        """

        # Get rotor rotating direction
        rot_dir = self.geo.rot_dir

        # Compute according to the speed
        Nr = self.elec.get_Nr(Time=Time)

        # Compute rotor initial angle (for synchronous machines, to align rotor d-axis and stator alpha-axis)
        A0 = self.get_angle_rotor_initial()

        # Case where normalization is a constant
        if unique(Nr).size == 1:
            # Define affine normalization between time and rotor angle
            Time.normalizations["angle_rotor"] = Norm_affine(
                slope=rot_dir * Nr[0] * 360 / 60, offset=A0 * 180 / pi
            )
            # Compute rotor angle array from normalization
            angle_rotor = Time.get_values(normalization="angle_rotor") * pi / 180

        else:
            # Calculate rotor angle from spee
            time = Time.get_values(is_smallestperiod=True)
            if time.size == 1:
                # Only one time step, no need to compute the position
                angle_rotor = array([A0])
            else:
                deltaT = time[1] - time[0]
                # Convert Nr from [rpm] to [rad/s] (time in [s] and angle_rotor in [rad])
                Ar = cumsum(rot_dir * deltaT * Nr * 2 * pi / 60)
                # Enforce first position to 0
                Ar = roll(Ar, 1)
                Ar[0] = 0
                angle_rotor = Ar + A0
            # Define vector normalization between time and rotor angle
            Time.normalizations["angle_rotor"] = Norm_vector(vector=angle_rotor)

        return angle_rotor
    from scipy.io import savemat


    def export_to_mat(self, file_path):
        """Export the main outputs to a .mat file


        Parameters
        ----------
        self : Output
            An Output object
        file_path : str
            Path to save the generated mat file
        """

        # Dict to save
        data_dict = dict()

        # Data size
        data_dict["Na_tot"] = self.simu.input.Na_tot
        data_dict["Nt_tot"] = self.simu.input.Nt_tot

        # Electrical data
        if self.elec is not None:
            if self.elec.OP is not None:
                data_dict["N0"] = self.elec.OP.N0
                I_dict = self.elec.OP.get_Id_Iq()
                data_dict["Id"] = I_dict["Id"]
                data_dict["Iq"] = I_dict["Iq"]
                if hasattr(self.elec.OP, "If_ref"):
                    data_dict["If"] = self.elec.OP.If_ref
                Is = self.elec.get_Is()
                if Is is not None:
                    data_dict["Is"] = Is.get_along("phase", "time")["I_s"]
        # Magnetic data
        if self.mag is not None:
            data_dict["time"] = self.mag.axes_dict["time"].get_values()
            data_dict["angle"] = self.mag.axes_dict["angle"].get_values()
            if self.mag.B is not None:
                data_dict["B_rad"] = self.mag.B.components["radial"].get_along(
                    "time", "angle"
                )["B_{rad}"]
                data_dict["B_tan"] = self.mag.B.components["tangential"].get_along(
                    "time", "angle"
                )["B_{circ}"]
            if self.mag.Tem is not None:
                data_dict["Tem"] = self.mag.Tem.get_along("time")["T_{em}"]
            if self.mag.Tem_av is not None:
                data_dict["Tem_av"] = self.mag.Tem_av
            if self.mag.Tem_rip_norm is not None:
                data_dict["Tem_rip_norm"] = self.mag.Tem_rip_norm
            if self.mag.Tem_rip_pp is not None:
                data_dict["Tem_rip_pp"] = self.mag.Tem_rip_pp
            if self.mag.Phi_wind_stator is not None:
                data_dict["Phi_wind_stator"] = self.mag.Phi_wind_stator.get_along(
                    "time", "phase"
                )["Phi_{wind}"]
            # if self.mag.emf is not None:
            #     data_dict["emf"] = self.mag.emf.get_along("time")
        # Save result
        savemat(file_path, data_dict)
    from numpy import pi


    def get_angle_rotor(self, Time=None):
        """Return the angular position of the rotor as a function of time from Time normalizations
        and or calculate angle_rotor and add it to Time normalization

        Parameters
        ----------
        self : Output
            an Output object
        Time: Data
            a time axis (SciDataTool Data object)

        Returns
        -------
        angle_rotor: ndarray
            angular position of the rotor as a function of time (vector) [rad]

        """

        # time axis is not provided -> use elec or mag time axis
        if Time is None:
            if self.elec.axes_dict is not None and "time" in self.elec.axes_dict:
                Time = self.elec.axes_dict["time"]
            elif self.mag.axes_dict is not None and "time" in self.mag.axes_dict:
                Time = self.mag.axes_dict["time"]
            else:
                raise Exception("No time axis given, cannot compute rotor angle")

        if "angle_rotor" in Time.normalizations:
            # angle rotor is stored in degrees as normalization of Time axis
            angle_rotor = Time.get_values(normalization="angle_rotor") * pi / 180
        else:
            # Recalculate rotor angular position over time (should not happen)
            self.get_logger().warning(
                "angle_rotor not in time normalizations, recalculate rotor angular position over time and add it to normalizations"
            )
            angle_rotor = self.comp_angle_rotor(Time)

        return angle_rotor
    def get_angle_rotor_initial(self):
        """Return the difference between the d axis angle of the stator and the rotor

        Parameters
        ----------
        self : Output
            an Output object

        Returns
        -------
        angle_rotor_initial: float
            difference between the d axis angle of the stator and the rotor [rad]

        """

        # Already available => Return
        if self.geo.angle_rotor_initial is not None:
            return self.geo.angle_rotor_initial
        else:  # Compute
            self.geo.angle_rotor_initial = self.simu.machine.comp_angle_rotor_initial()
            return self.geo.angle_rotor_initial
    # -*- coding: utf-8 -*-

    from .....Methods.Output.Output.getter import GetOutError
    from .....Classes.OutGeoLam import OutGeoLam


    def get_BH_rotor(self):
        """Return the B(H) curve of the rotor material

        Parameters
        ----------
        self : Output
            an Output object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        # Already available => Return
        if (
            self.geo is not None
            and self.geo.rotor is not None
            and self.geo.rotor.BH_curve is not None
        ):
            return self.geo.rotor.BH_curve

        # Check if possible to get the BH curve
        if (
            self.simu is None
            or self.simu.machine is None
            or self.simu.machine.rotor is None
            or self.simu.machine.rotor.mat_type is None
        ):
            raise GetOutError(
                "Output.simu.machine.rotor.mat_type is not Set, can't get the B(H) curve"
            )
        mat_type = self.simu.machine.rotor.mat_type
        if mat_type.mag is None:
            raise GetOutError("rotor materials magnetic property is not set")

        # Compute and store the BH curve
        BH = mat_type.mag.get_BH()
        if self.geo.rotor is None:
            self.geo.rotor = OutGeoLam()
            self.geo.rotor._set_None()
        self.geo.rotor.BH_curve = BH

        return BH


    class BHShapeError(Exception):
        """Raised when the BH curve has not the expected shape"""

        pass
    # -*- coding: utf-8 -*-

    from .....Methods.Output.Output.getter import GetOutError
    from .....Classes.OutGeoLam import OutGeoLam


    def get_BH_stator(self):
        """Return the B(H) curve of the stator material

        Parameters
        ----------
        self : Output
            an Output object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        # Already available => Return
        if (
            self.geo is not None
            and self.geo.stator is not None
            and self.geo.stator.BH_curve is not None
        ):
            return self.geo.stator.BH_curve

        # Check if possible to get the BH curve
        if (
            self.simu is None
            or self.simu.machine is None
            or self.simu.machine.stator is None
            or self.simu.machine.stator.mat_type is None
        ):
            raise GetOutError(
                "Output.simu.machine.stator.mat_type is not Set, can't get the B(H) curve"
            )
        mat_type = self.simu.machine.stator.mat_type
        if mat_type.mag is None:
            raise GetOutError("stator materials magnetic property is not set")

        # Compute and store the BH curve
        BH = mat_type.mag.get_BH()
        if self.geo.stator is None:
            self.geo.stator = OutGeoLam()
            self.geo.stator._set_None()
        self.geo.stator.BH_curve = BH

        return BH


    class BHShapeError(Exception):
        """Raised when the BH curve has not the expected shape"""

        pass
    def get_data_from_str(self, data_str):
        """Return the data object corresponding to the data str

        Parameters
        ----------
        self : Output
            an Output object
        data_str : string
            a string corresponding to a data object

        Returns
        -------
        data : Data
            a Data object

        """

        # Get Data object names
        phys = getattr(self, data_str.split(".")[0])
        if "get_" in data_str.split(".")[1]:  # get method
            if "[" in data_str.split(".")[1]:  # dict
                d = getattr(phys, data_str.split(".")[1].split("[")[0])()
                data = d[data_str.split("[")[1].rstrip("]")]
            else:
                data = getattr(phys, data_str.split(".")[1])()
        elif "[" in data_str.split(".")[1]:  # dict
            d = getattr(phys, data_str.split(".")[1].split("[")[0])
            data = d[data_str.split(".")[1].split("[")[1].rstrip("]")]
        else:
            data = getattr(phys, data_str.split(".")[1])

        # If dict with no specified key -> take first key
        if isinstance(data, dict):
            data2 = data[list(data.keys())[0]]
        else:
            data2 = data

        return data2
    from .....Functions.Plot import fft_dict


    def get_fund_harm(self, data):
        """Return the fundamental harmonic of the physical quantity in the data object

        Parameters
        ----------
        self : Output
            an Output object
        data : Data
            a Data object

        Returns
        -------
        fund_harm: dict
            Dict containing axis name as key and frequency/order/wavenumber of fundamental harmonic as value

        """

        if data.symbol in ["B", "AGSF", "Is", "Phi_{wind}"]:
            # Init output dict
            fund_harm = dict()

            axes_list = data.get_axes()

            # Get machine pole pair number
            p = self.simu.machine.get_pole_pair_number()

            # Get electrical fundamental frequency
            f_elec = self.elec.OP.get_felec()

            # Loop on axes to express the fundamental harmonic of the Data object
            # including normalizations
            for axe in axes_list:
                # Init fundamental value to None for current axis
                coeff = None
                is_match = False

                # Search if the current axis in SciDataTool axis dictionary
                if axe.name in fft_dict.keys():
                    # If yes, find the axis name of the fft
                    axe_fft = fft_dict[axe.name]
                    is_match = True
                elif axe.name in fft_dict.values():
                    axe_fft = axe.name
                    is_match = True

                if is_match:
                    # Assign fundamental value depending on axis name
                    if axe_fft == "freqs":
                        coeff = f_elec
                        axe_fft = "frequency"
                    elif axe_fft == "wavenumber":
                        coeff = p

                    # Add in fund_harm dict the values with different normalizations
                    if coeff is not None:
                        # Assign fundamental value depending on physical quantity
                        if data.symbol == "AGSF":
                            coeff = 2 * coeff
                        # Store value in dict
                        fund_harm[axe_fft] = coeff

                        # Add also normalizations in dict
                        for key, norm in axe.normalizations.items():
                            fund_harm[key] = norm.normalize(fund_harm[axe_fft])

        # Cannot calculate dict of fundamental harmonic values
        else:
            fund_harm = None

        return fund_harm
