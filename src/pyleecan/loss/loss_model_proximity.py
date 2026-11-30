    import numpy as np

    from ....Functions.MeshSolution.get_frame_meshsolution import get_frame_meshsolution


    def comp_loss_freq(self):
        """Calculate proximity loss density assuming it is given by an eddy-current loss model depending on frequency:

            P = k_p * f^2 * B^2

        Parameters
        ----------
        self: LossModelProximity
            a LossModelProximity object

        Returns
        -------
        Pprox_density : ndarray
            Average proximity loss density (frequency=0Hz) for all elements [W/m3]
        Pprox_dict: {ndarray}
            Dict containing the array of proximity losses by contribution and for all frequencies in magnetic flux density [W]
        freqs: ndarray
            frequency vector of magnetic flux density harmonics [Hz]
        """

        if self.parent.parent.parent is None:
            raise ValueError(
                "Cannot calculate proximity losses if simu is not in an Output"
            )
        else:
            output = self.parent.parent.parent

        machine = output.simu.machine

        lamination = machine.stator if "stator" in self.group else machine.rotor
        Lst = lamination.L1

        # Compute the Proximity loss coefficient (if not enforced)
        if self.k_p is None:
            self.comp_coeff()
        k_p = self.k_p

        # Get fundamental frequency
        felec = output.elec.OP.get_felec()

        # Get magnetic meshsolution and label suffix of the frame in which group quantities are calculated
        meshsol, suffix = get_frame_meshsolution(output, self.group, "proximity losses")

        if "B" + suffix in meshsol:
            Bvect = meshsol["B" + suffix].field
        else:
            raise ValueError(
                "Cannot calculate proximity losses if B is not in meshsolution"
            )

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

        # Compute the loss density for each frequency and element
        Pprox_density = k_p * freqs[:, None] ** 2 * Bfft_square

        # Integrate volumic density over core volume to get loss value
        Pprox = Lst * per_a * np.matmul(Pprox_density, Se)

        # Sum over frequencies to get average loss density value per element
        Pprox_density = np.sum(Pprox_density, axis=0, keepdims=True)

        # Store losses contribution for each frequency in dict
        Pprox_dict = {self.group + " losses": Pprox}

        # Get eddy-current proximity loss polynomial coefficient
        A = np.sum(Pprox) / felec**2
        self.coeff_dict = {"2.0": A}

        return Pprox_density, Pprox_dict, freqs
    import numpy as np

    from ....Functions.MeshSolution.get_frame_meshsolution import get_frame_meshsolution


    def comp_loss_time(self, axes_dict, is_mirror):
        """Calculate proximity loss density over time

            Pprox_density = k_p * (dB/dt)^2

        Parameters
        ----------
        self: LossModelProximity
            a LossModelProximity object
        axes_dict: {Data}
            Dict containing Time (including (anti-)periodicties) and Indices axes used in any Loss module
        is_mirror : bool
            True to mirror magnetic mesh quantities calculate in stator and rotor frames to get the same Time axis

        Returns
        -------
        Pprox_density : ndarray
            Proximity loss density function of time and elements [W/m3]
        Pprox_dict: {ndarray}
            Dict containing the array of proximity losses over time
        """

        if self.parent.parent.parent is None:
            raise ValueError(
                "Cannot calculate proximity losses if simu is not in an Output"
            )
        else:
            output = self.parent.parent.parent

        machine = output.simu.machine

        lamination = machine.stator if "stator" in self.group else machine.rotor
        Lst = lamination.L1

        # Compute the Proximity loss coefficient (if not enforced)
        if self.k_p is None:
            self.comp_coeff()
        k_p = self.k_p

        # Get magnetic meshsolution and label suffix of the frame in which group quantities are calculated
        meshsol, suffix = get_frame_meshsolution(output, self.group, "proximity losses")

        if "B" + suffix in meshsol:
            Bvect = meshsol["B" + suffix].field
        else:
            raise ValueError(
                "Cannot calculate proximity losses if B is not in meshsolution"
            )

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
            # Rebuild mesh quantities on time steps given by axes_dict
            time_val = axes_dict["time"].get_values(is_smallestperiod=True)
            dB_dt = dB_dt_v.get_xyz_along(
                "time=axis_data",
                "indice=" + str(Igrp),
                "z=mean",
                axis_data={"time": time_val},
            )
        else:
            dB_dt = dB_dt_v.get_xyz_along(
                "time[smallestperiod]", "indice=" + str(Igrp), "z=mean"
            )

        # Compute the loss density for each element function of time
        Pprox_density = k_p / (2 * np.pi**2) * (dB_dt["comp_x"] ** 2 + dB_dt["comp_y"] ** 2)

        # Integrate volumic density over core volume
        Pprox = Lst * per_a * np.matmul(Pprox_density, Se)

        Pprox_dict = {self.group + " losses": Pprox}

        # Get fundamental frequency
        felec = output.elec.OP.get_felec()

        # Save coefficients to rebuild losses for same (Id,Iq) but at a different speed
        A = Pprox.mean() / felec**2
        self.coeff_dict = {"2": A}

        return Pprox_density, Pprox_dict
