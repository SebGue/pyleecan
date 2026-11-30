    from numpy import angle


    def set_Id_Iq(self, Id, Iq):
        """Set the value for Id and Iq

        Parameters
        ----------
        self : OPdq
            An OPdq object
        Id : float
            Id value to set [Arms]
        Iq : float
            Iq value to set [Arms]
        """

        if Id == 0 and Iq == 0:
            self.I0_ref = 0
            self.IPhi0_ref = 0
        else:
            Z = Id + 1j * Iq
            self.I0_ref = abs(Z)
            self.IPhi0_ref = angle(Z)
    def set_U0_UPhi0(self, U0, UPhi0):
        """Set the value for I0 and IPhi0

        Parameters
        ----------
        self : OPslip
            An OPslip object
        U0 : float
            U0 value to set [Arms]
        UPhi0 : float
            UPhi0 value to set [rad]
        """

        self.U0_ref = U0
        self.UPhi0_ref = UPhi0
    from numpy import angle


    def set_Ud_Uq(self, Ud, Uq):
        """Set the value for Ud and Uq

        Parameters
        ----------
        self : OPdq
            An OPdq object
        Ud : float
            Ud value to set [Arms]
        Uq : float
            Uq value to set [Arms]
        """

        if Ud == 0 and Uq == 0:
            self.U0_ref = 0
            self.UPhi0_ref = 0
        else:
            Z = Ud + 1j * Uq
            self.U0_ref = abs(Z)
            self.UPhi0_ref = angle(Z)
