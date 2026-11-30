    def get_slip(self):
        """Returns the Rotor mechanical slip

        Parameters
        ----------
        self : OPslip
            An OPslip object

        Returns
        -------
        slip : float
            Rotor mechanical slip
        """

        return self.slip_ref
    def get_U0_UPhi0(self):
        """Return U0 and UPhi0

        Parameters
        ----------
        self : OPdq
            An OPdq object

        Returns
        -------
        U_dict : dict
            Dict with key "U0", "UPhi0"
        """

        return {"U0": self.U0_ref, "UPhi0": self.UPhi0_ref}
    from numpy import exp


    def get_Ud_Uq(self):
        """Return Ud and Uq

        Parameters
        ----------
        self : OPslip
            An OPslip object

        Returns
        -------
        U_dict : dict
            Dict with key "Ud", "Uq"
        """

        if self.UPhi0_ref is None:
            UPhi0_ref = 0
        else:
            UPhi0_ref = self.UPhi0_ref

        Z = self.U0_ref * exp(1j * UPhi0_ref)

        return {"Ud": Z.real, "Uq": Z.imag}
    def set_I0_Phi0(self, I0, Phi0):
        """Set the value for I0 and IPhi0

        Parameters
        ----------
        self : OPslip
            An OPslip object
        I0 : float
            I0 value to set [Arms]
        Phi0 : float
            IPhi0 value to set [rad]
        """

        self.I0_ref = I0
        self.IPhi0_ref = Phi0
