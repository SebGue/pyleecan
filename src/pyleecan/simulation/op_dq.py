    def get_slip(self):
        """Returns the Rotor mechanical slip

        Parameters
        ----------
        self : OPdq
            An OPdq object

        Returns
        -------
        slip : float
            Rotor mechanical slip (0 for synchronous machines)
        """

        return 0
    from numpy import angle, pi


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

        if self.Ud_ref is None or self.Uq_ref is None:
            return {"U0": None, "UPhi0": None}

        else:
            Z = self.Ud_ref + 1j * self.Uq_ref
            return {"U0": abs(Z), "UPhi0": angle(Z) % (2 * pi)}
    def get_Ud_Uq(self):
        """Return Ud and Uq

        Parameters
        ----------
        self : OPdq
            An OPdq object

        Returns
        -------
        U_dict : dict
            Dict with key "Ud", "Uq"
        """

        return {"Ud": self.Ud_ref, "Uq": self.Uq_ref}
    from numpy import exp


    def set_I0_Phi0(self, I0, Phi0):
        """Set the value for I0 and IPhi0

        Parameters
        ----------
        self : OPdq
            An OPdq object
        I0 : float
            I0 value to set [Arms]
        Phi0 : float
            IPhi0 value to set [rad]
        """

        if I0 == 0:
            self.Id_ref = 0
            self.Iq_ref = 0
        else:
            Z = I0 * exp(1j * Phi0)
            self.Id_ref = Z.real
            self.Iq_ref = Z.imag
