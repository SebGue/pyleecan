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
