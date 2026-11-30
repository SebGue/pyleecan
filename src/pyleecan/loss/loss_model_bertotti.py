    import numpy as np
    from scipy.optimize import curve_fit


    @staticmethod
    def comp_loss_val(xdata, k_hy, k_ed, k_ex, alpha_B):
        """A function that compute the loss with respect to the maximum value and the frequency of the magnetic flux density

        Parameters
        ----------
        xdata : ndarray
            input matrix with f in the first line and B in the second line
        k_hy : float
            hysteresis loss coefficient
        k_ed : float
            Eddy current loss coefficient
        k_ex : float
            excess loss coefficient
        alpha_B : float
            hysteresis flux density amplitude exponent

        Returns
        -------
        loss : ndarray
            loss for each value of f and B in the input array
        """

        f = xdata[0]
        B = xdata[1]

        return k_hy * f * B**alpha_B + k_ed * (f * B) ** 2 + k_ex * (f * B) ** 1.5


    def comp_coeff(self, material):
        """Enables to compute the coefficients of the loss model with a curve fitting
        on loss data stored in the material (stored in self.k_hy, self.k_ed, self.k_ex)

        Parameters
        ----------
        self : LossModelBertotti
            A loss model to compute Bertotti losses
        material : Material
            A material object, corresponding to the material used in the electrical machine.
            This material object must contain loss data as an ImportMatrixVal object.
            This matrix must contain 3 rows, correspoding to the excitation frequency (Hz),
            the peak magnetic flux density (T), and the loss density (W/kg) in this order.
        """

        parameter_names = ["k_hy", "k_ed", "k_ex", "alpha_B"]
        parameters = [getattr(self, name) for name in parameter_names]
        free_indices = [index for index, value in enumerate(parameters) if value is None]

        def comp_loss(xdata, *free_parameters):
            """A function that compute the loss with respect to the maximum value and the frequency of the magnetic flux density

            Parameters
            ----------
            xdata : ndarray
                input matrix with f in the first line and B in the second line
            *free_parameters : float
                Values of the coefficients that are not fixed on the loss model

            Returns
            -------
            loss : ndarray
                loss for each value of f and B in the input array
            """

            fitted_parameters = parameters.copy()
            for index, value in zip(free_indices, free_parameters):
                fitted_parameters[index] = value

            return comp_loss_val(xdata, *fitted_parameters)

        loss_data = material.mag.LossData.get_data()

        f = loss_data[0]
        B = loss_data[1]
        loss = loss_data[2]

        xdata = np.array([f, B])
        ydata = np.array(loss)

        if free_indices:
            popt, _ = curve_fit(
                comp_loss,
                xdata,
                ydata,
                p0=np.ones(len(free_indices)),
                bounds=(
                    np.zeros(len(free_indices)),
                    np.full(len(free_indices), np.inf),
                ),
            )

            for index, value in zip(free_indices, popt):
                setattr(self, parameter_names[index], value)
    from numpy import abs as np_abs
    from numpy import matmul
    from numpy import sqrt as np_sqrt
    from numpy import sum as np_sum


    def comp_loss(self, meshsol=None):
        """Calculate loss density in iron core given by group "stator core" or "rotor core"
        assuming power density is given by a Bertotti model

            Pcore = k_hy * f * B^2 + k_ed * (f B)^2 + k_ex * (f B)^1.5

        Parameters
        ----------
        self: LossModelBertotti
            a LossModelBertotti object
        meshsol : MeshSolution
            magnetic meshsolution with stator and rotor solutions merged (default: OutMag.get_meshsolution())

        Returns
        -------
        Pcore_density : ndarray
            Core loss density function of frequency and elements [W/m3]
        freqs: ndarray
            frequency vector [Hz]
        """

        if self.parent.parent.parent is None:
            raise ValueError("Cannot calculate core losses if simu is not in an Output")
        else:
            output = self.parent.parent.parent

        machine = output.simu.machine

        per_a = output.geo.per_a
        if output.geo.is_antiper_a:
            per_a *= 2

        lamination = machine.stator if "stator" in self.group else machine.rotor
        Lst = lamination.L1
        # Taking into account the stacking factor
        Kf = lamination.Kf1
        rho = lamination.mat_type.struct.rho

        # Compute the coefficients only if at least one is not provided
        if None in [self.k_hy, self.k_ed, self.k_ex]:
            material = lamination.mat_type
            self.comp_coeff(material)

        # Get loss coefficients
        # The loss data are given in W/kg, but the loss density in pyleecan are computed in W/m^3
        k_hy = self.k_hy / Kf * rho
        k_ed = self.k_ed / Kf * rho
        k_ex = self.k_ex / Kf * rho

        # Get fundamental frequency
        felec = output.elec.OP.get_felec()

        if output.mag is None:
            raise ValueError("Cannot calculate core losses if OutMag is None")

        if meshsol is None:
            if output.mag.meshsolution is None:
                raise ValueError("Cannot calculate core losses if OutMag.meshsolution is None")
            # Merge stator and rotor frame solutions on the same Time axis
            meshsol = output.mag.get_meshsolution()

        group_list = list(meshsol.group.keys())

        if self.group not in group_list:
            raise ValueError("Cannot calculate core losses for group=" + self.group)

        try:
            solution_B = meshsol["B"]
        except KeyError:
            raise KeyError("Cannot calculate core losses if B is not in meshsolution")

        # Get element indices associated to group
        Igrp = meshsol.group[self.group]

        # Get element surface associated to group
        Se = meshsol.mesh.get_element_area()[Igrp]

        Bvect = solution_B.field
        axes_list = Bvect.get_axes()
        Time_orig = axes_list[0]
        Time = Time_orig.copy()

        # Check Time axis periodicity in function of group
        is_change_Time = False
        if "rotor" in self.group:
            if "antiperiod" in Time_orig.symmetries:
                Time.symmetries = {"period": Time_orig.symmetries["antiperiod"]}
                is_change_Time = True
        if is_change_Time:
            for comp in Bvect.components.values():
                comp.axes[0] = Time

        # # Plot 2D to check periodicity
        # # ii = Igrp[0]
        # ii = 1560
        # Bvect.components["comp_x"].plot_2D_Data(
        #     "time",
        #     "indice[" + str(ii) + "]",
        #     data_list=[Bvect.components["comp_y"]],
        #     legend_list=["Bx", "By"],
        # )

        # Bvect.components["comp_x"].plot_2D_Data(
        #     "freqs",
        #     "indice[" + str(ii) + "]",
        #     data_list=[Bvect.components["comp_y"]],
        #     legend_list=["Bx", "By"],
        # )

        # Compute magnetic flux density FFT
        Bfft = Bvect.get_xyz_along("freqs", "indice=" + str(Igrp), "z=mean")
        freqs = Bfft["freqs"]
        Bfft_magnitude = np_sqrt(np_abs(Bfft["comp_x"]) ** 2 + np_abs(Bfft["comp_y"]) ** 2)

        # Compute the loss density for each element and each frequency
        Pcore_density = k_ed * (freqs[:, None] * Bfft_magnitude) ** 2
        Pcore_density += k_hy * freqs[:, None] * Bfft_magnitude**2
        Pcore_density += k_ex * (freqs[:, None] * Bfft_magnitude) ** 1.5

        if is_change_Time:
            # Change periodicity back to original periodicity
            for comp in Bvect.components.values():
                comp.axes[0] = Time_orig

        # Get frequency orders
        n = freqs / felec

        # Integrate loss density over group volume to get polynomial coefficients
        coeff = Lst * per_a * matmul(Bfft_magnitude**2, Se)
        # Get polynomial coefficient
        B = np_sum(k_ed * coeff * n**2)

        coeff = Lst * per_a * matmul(Bfft_magnitude**1.5, Se)
        # Get polynomial coefficient
        C = np_sum(k_ex * coeff * n**1.5)

        coeff = Lst * per_a * matmul(Bfft_magnitude**2, Se)
        # Get polynomial coefficient
        A = np_sum(k_hy * coeff * n)

        self.coeff_dict = {"1": A, "2": B, "1.5": C}

        return Pcore_density, freqs
