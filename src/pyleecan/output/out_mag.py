    # -*- coding: utf-8 -*-


    def clean(self, clean_level=1):
        """Clean Magnetics standard outputs depending on cleaning level

        Parameters
        ----------
        self : OutMag
            the OutMag object to update
        clean_level : int
            Value to indicate which fields to clean in OutMag (default=1/min=0/max=4/5=LUT)

        """

        # if clean_level = 0:
        # keep all outputs

        if clean_level == 5:  # LUT
            # Keep B, Tem_slice, Phi_wind_slice
            self.meshsolution = None
            self.Tem = None
            self.Phi_wind = None
            self.Phi_wind_stator = None
            self.emf = None
            self.internal = None
            self.axes_dict = None
            return

        if clean_level > 0:
            # clean meshsolution
            self.meshsolution = None

        if clean_level > 1:
            # clean airgap flux density
            self.B = None

        if clean_level > 2:
            # clean Tem/Phi_wind quantities
            self.Tem = None
            self.Tem_slice = None
            self.Phi_wind_slice = None
            self.Phi_wind_stator = None
            self.Phi_wind = None
            self.emf = None

        if clean_level > 3:
            # clean all internal outputs
            self.internal = None
            self.axes_dict = None

        else:
            # clean internal depending on log_level
            self.internal.clean(clean_level)
    def comp_emf(self):
        """Compute the Electromotive force [V]

        Parameters
        ----------
        self : OutMag
            an OutMag object

        """

        # Get stator winding flux
        Phi_wind = self.Phi_wind[self.parent.simu.machine.stator.get_label()]

        EMF = Phi_wind.get_data_along("time=derivate", "phase")

        EMF.name = "Stator Winding Electromotive Force"
        EMF.unit = "V"
        EMF.symbol = "EMF"

        self.emf = EMF
    from numpy import pi


    def comp_power(self):
        """Compute the Ouput power

        Parameters
        ----------
        self : OutMag
            An OutMag object
        """

        if (
            self.parent is not None
            and self.parent.elec is not None
            and self.parent.elec.OP.get_N0() is not None
            and self.Tem_av is not None
        ):
            self.Pem_av = 2 * pi * self.parent.elec.OP.get_N0() / 60 * self.Tem_av
        else:
            self.Pem_av = None
    from numpy import pi

    from ....Functions.SciDataTool.derivation_integration import integrate


    def comp_torque_MT(self):
        """Compute the rotor electromagnetic torque from Maxwell Stress Tensor.

        Parameters
        ----------
        self : OutMag
            an OutMag object

        Returns
        -------
        Tem_slice : ndarray
            Rotor electromagnetic torque per slice [N]

        """
        Tem_slice = None
        B = self.B

        if (
            B is not None
            and "radial" in B.components.keys()
            and "tangential" in B.components.keys()
        ):
            machine = self.parent.simu.machine

            # Load airgap Maxwell Stress Tensor
            Brphiz = B.get_rphiz_along(
                "time[smallestperiod]",
                "angle[smallestperiod]",
                "z[smallestpattern]",
                is_squeeze=False,
            )

            Br = Brphiz["radial"]
            Bt = Brphiz["tangential"]

            if self.Rag is None:
                R = machine.comp_Rgap_mec()
            else:
                R = self.Rag

            # Magnetic void permeability
            mu_0 = 4 * pi * 1e-7

            # Integrate over angle to get the electromagnetic torque per slice
            Nper, _ = B.get_axes()[1].get_periodicity()
            Tem_slice = (
                R**2
                / mu_0
                * integrate(
                    values=Br * Bt,
                    ax_val=Brphiz["angle"],
                    index=1,
                    Nper=Nper,
                    is_aper=False,
                    is_phys=True,
                )[:, 0, :]
            )

            if Tem_slice.ndim == 1:
                Tem_slice = Tem_slice[:, None]

        return Tem_slice
