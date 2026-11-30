    import numpy as np

    from ....Functions.MeshSolution.get_frame_meshsolution import get_frame_meshsolution


    def comp_loss_freq(self):
        """Calculate loss density in iron core given by group "stator core" or "rotor core"
        assuming power density is given by a Steinmetz model depending on frequency:

            Pcore = Ph + Pe = k_hy * f^alpha_f * B^alpha_B + k_ed * f^2 * B^2

        Parameters
        ----------
        self: LossModelSteinmetz
            a LossModelSteinmetz object

        Returns
        -------
        Pcore_density : ndarray
            Average core loss density (frequency=0Hz) for all elements [W/m3]
        Pcore_dict: {ndarray}
            Dict containing the array of core losses by contribution and for all frequencies in magnetic flux density [W]
        freqs: ndarray
            frequency vector of magnetic flux density harmonics [Hz]
        """

        if self.parent.parent.parent is None:
            raise ValueError("Cannot calculate core losses if simu is not in an Output")
        else:
            output = self.parent.parent.parent

        machine = output.simu.machine

        lamination = machine.stator if "stator" in self.group else machine.rotor
        Lst = lamination.L1
        # Taking into account the stacking factor
        if self.is_stacking_factor:
            Kf = lamination.Kf1
        else:
            Kf = 1
        rho = lamination.mat_type.struct.rho

        # Compute the coefficients only if at least one is not provided (the others being enforced by Loss.run())
        if None in [self.k_hy, self.k_ed, self.alpha_f, self.alpha_B]:
            material = lamination.mat_type
            self.comp_coeff(material)

        # Get loss coefficients
        # The loss data are given in W/kg, but the loss density in pyleecan are computed in W/m^3
        k_hy = self.k_hy * rho
        k_ed = self.k_ed * rho
        alpha_f = self.alpha_f
        alpha_B = self.alpha_B

        # Get fundamental frequency
        felec = output.elec.OP.get_felec()

        # Get magnetic meshsolution and label suffix of the frame in which group quantities are calculated
        meshsol, suffix = get_frame_meshsolution(output, self.group, "core losses")

        if "B" + suffix in meshsol:
            Bvect = meshsol["B" + suffix].field
        else:
            raise ValueError("Cannot calculate core losses if B is not in meshsolution")

        # Get mesh spatial symmetries (including (anti)-periodicities)
        per_a = meshsol.mesh.sym

        # Get element indices associated to group
        Igrp = meshsol.group[self.group]

        # Get element surface associated to group
        Se = meshsol.mesh.get_element_area()[Igrp]

        # Compute magnetic flux density FFT
        Bfft = Bvect.get_xyz_along("freqs", "indice=" + str(Igrp), "z=mean")
        freqs = Bfft["freqs"]
        Bfft_square = np.abs(Bfft["comp_x"]) ** 2 + np.abs(Bfft["comp_y"]) ** 2

        # Compute the loss density for each element and each frequency
        Pcore_density_hys = (
            k_hy / Kf * freqs[:, None] ** alpha_f * Bfft_square ** (alpha_B / 2)
        )
        Pcore_density_edd = k_ed / Kf * freqs[:, None] ** 2 * Bfft_square

        # Sum all core losses contribution and sum over frequencies to get average loss density value per element
        Pcore_density = np.sum(Pcore_density_hys + Pcore_density_edd, axis=0, keepdims=True)

        # Integrate volumic density over core volume to get loss value per contribution
        Pcore_hys = Lst * per_a * np.matmul(Pcore_density_hys, Se)
        Pcore_edd = Lst * per_a * np.matmul(Pcore_density_edd, Se)

        # Sum all core losses contributions
        Pcore = Pcore_hys + Pcore_edd

        # Store losses contribution for each frequency in dict
        Pcore_dict = {
            self.group + " losses": Pcore,
            self.group + " hysteresis": Pcore_hys,
            self.group + " eddy current": Pcore_edd,
        }

        # Get hysteresis loss polynomial coefficient
        A = np.sum(Pcore_hys) / felec**alpha_f

        # Get eddy-current loss polynomial coefficient
        B = np.sum(Pcore_edd) / felec**2

        # Store polynom coefficients in dict
        self.coeff_dict = {str(float(alpha_f)): A, "2.0": B}

        return Pcore_density, Pcore_dict, freqs
    import numpy as np

    from ....Functions.MeshSolution.get_frame_meshsolution import get_frame_meshsolution


    def comp_loss_time(self, axes_dict, is_mirror):
        """Calculate loss density over time in iron core given by group "stator core" or "rotor core"
        assuming power density is given by a Steinmetz model

        The equations are given in :
        A Dynamic Core Loss Model for Soft Ferromagnetic and Power Ferrite Materials in Transient Finite Element Analysis.
        Lin, D. & Zhou, P. & Fu, Weinong & Badics, Zsolt & Cendes, Z.J.. (2004).
        IEEE Transactions on Magnetics. 40. 1318-1321. 10.1109/TMAG.2004.825025.

        Parameters
        ----------
        self: LossModelBertotti
            a LossModelBertotti object
        axes_dict: {Data}
            Dict containing Time (including (anti-)periodicties) and Indices axes used in any Loss module
        is_mirror : bool
            True to mirror magnetic mesh quantities calculate in stator and rotor frames to get the same Time axis

        Returns
        -------
        Pcore_density : ndarray
            Core loss density function of time and elements [W/m3]
        Pcore_dict: {ndarray}
            Dict containing the array of core losses over time
        """

        if self.parent.parent.parent is None:
            raise ValueError("Cannot calculate core losses if simu is not in an Output")
        else:
            output = self.parent.parent.parent

        machine = output.simu.machine

        lamination = machine.stator if "stator" in self.group else machine.rotor

        Lst = lamination.L1
        # Taking into account the stacking factor
        if self.is_stacking_factor:
            Kf = lamination.Kf1
        else:
            Kf = 1
        rho = lamination.mat_type.struct.rho

        # Compute the coefficients only if at least one is not provided
        if None in [self.k_hy, self.k_ed, self.alpha_f, self.alpha_B]:
            material = lamination.mat_type
            self.comp_coeff(material)

        # Get loss coefficients
        # The loss data are given in W/kg, but the loss density in pyleecan are computed in W/m^3
        k_hy = self.k_hy * rho  # Not used in Bertotti time-dependant model
        k_ed = self.k_ed * rho

        # B exponent in hysteresis loss model
        alpha_f = self.alpha_f
        alpha_B = self.alpha_B

        # Get magnetic meshsolution and label suffix of the frame in which group quantities are calculated
        meshsol, suffix = get_frame_meshsolution(output, self.group, "core losses")

        if "B" + suffix in meshsol:
            Bvect = meshsol["B" + suffix].field
        else:
            raise ValueError("Cannot calculate core losses if B is not in meshsolution")

        if "H" + suffix in meshsol:
            Hvect = meshsol["H" + suffix].field
        else:
            raise ValueError("Cannot calculate core losses if H is not in meshsolution")

        # Get mesh spatial symmetries (including (anti)-periodicities)
        per_a = meshsol.mesh.sym

        # Get surface and number of all elements
        Se_all = meshsol.mesh.get_element_area()

        # Get element indices associated to group
        Igrp = meshsol.group[self.group]

        # Get element surface associated to group
        Se = Se_all[Igrp]

        # Compute magnetic flux density derivative over time
        dB_dt_v = Bvect.get_vectorfield_along("time=derivate", "indice", "z")

        if is_mirror:
            # Rebuild magnet mesh quantities on time steps given by axes_dict
            time_val = axes_dict["time"].get_values(is_smallestperiod=True)
            H = Hvect.get_xyz_along(
                "time=axis_data",
                "indice=" + str(Igrp),
                "z=mean",
                axis_data={"time": time_val},
            )
            dB_dt = dB_dt_v.get_xyz_along(
                "time=axis_data",
                "indice=" + str(Igrp),
                "z=mean",
                axis_data={"time": time_val},
            )
        else:
            H = Hvect.get_xyz_along("time[smallestperiod]", "indice=" + str(Igrp), "z=mean")
            dB_dt = dB_dt_v.get_xyz_along(
                "time[smallestperiod]", "indice=" + str(Igrp), "z=mean"
            )

        # Compute the loss density for each element function of time
        Pcore_density_hys = (
            np.abs(H["comp_x"] * dB_dt["comp_x"]) ** (2 / alpha_B)
            + np.abs(H["comp_y"] * dB_dt["comp_y"]) ** (2 / alpha_B)
        ) ** (alpha_B / 2) / Kf

        Pcore_density_edd = (
            1 / (2 * np.pi**2) * k_ed / Kf * (dB_dt["comp_x"] ** 2 + dB_dt["comp_y"] ** 2)
        )

        # Integrate volumic density over core volume
        Pcore_hys = Lst * per_a * np.matmul(Pcore_density_hys, Se)
        Pcore_edd = Lst * per_a * np.matmul(Pcore_density_edd, Se)

        # Sum all core losses contribution
        Pcore = Pcore_hys + Pcore_edd

        Pcore_density = Pcore_density_hys + Pcore_density_edd

        Pcore_dict = {
            self.group + " losses": Pcore,
            self.group + " hysteresis": Pcore_hys,
            self.group + " eddy current": Pcore_edd,
        }

        # Get fundamental frequency
        felec = output.elec.OP.get_felec()

        # Save coefficients to rebuild losses for same (Id,Iq) but at a different speed
        A = Pcore_hys.mean() / felec**alpha_f
        B = Pcore_edd.mean() / felec**2
        self.coeff_dict = {"2": A, str(alpha_f): B}

        return Pcore_density, Pcore_dict
