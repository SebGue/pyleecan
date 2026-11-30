    from ....Methods.Simulation.Input import InputError


    def get_felec(self, p=None):
        """Returns the electrical frequency

        Parameters
        ----------
        self : OPslip
            An OPslip object
        p: int
            pole pair number

        Returns
        -------
        felec : float
            Electrical Frequency [Hz]
        """

        if self.slip_ref is None:
            raise InputError("OPslip object can't have felec and slip_ref both None")

        if p is None and (self.felec is None or self.N0 is None):
            machine = self.get_machine_from_parent()
            if machine is None:
                raise InputError("OPslip object can't find machine parent to compute felec")

            p = machine.get_pole_pair_number()

        if self.felec is not None:
            return self.felec

        # Compute felec if possible
        if self.N0 is None:
            raise InputError("OPslip object can't have felec and N0 both None")

        if self.slip_ref != 1:
            self.felec = self.N0 * p / (60 * (1 - self.slip_ref))
        else:
            raise InputError(
                "Cannot calculate felec if slip_ref=1, felec must be enforced and N0 set to None or 0s"
            )

        return self.felec
    def get_I0_Phi0(self):
        """Return I0 and Phi0

        Parameters
        ----------
        self : OPslip
            An OPslip object

        Returns
        -------
        I_dict : dict
            Dict with key "I0", "Phi0"
        """

        return {"I0": self.I0_ref, "Phi0": self.IPhi0_ref}
    from numpy import exp


    def get_Id_Iq(self):
        """Return Id and Iq

        Parameters
        ----------
        self : OPslip
            An OPslip object

        Returns
        -------
        I_dict : dict
            Dict with key "Id", "Iq"
        """

        if self.IPhi0_ref is None:
            IPhi0_ref = 0
        else:
            IPhi0_ref = self.IPhi0_ref

        Z = self.I0_ref * exp(1j * IPhi0_ref)

        return {"Id": Z.real, "Iq": Z.imag}
    from ....Methods.Simulation.Input import InputError


    def get_N0(self, p=None):
        """Returns the Rotor speed

        Parameters
        ----------
        self : OPslip
            An OPslip object
        p: int
            pole pair number

        Returns
        -------
        N0 : float
            Rotor speed [rpm]
        """

        if self.slip_ref is None:
            raise InputError("OPslip object can't have felec and slip_ref both None")

        if self.N0 is not None:
            return self.N0

        # Compute N0 if possible
        if self.felec is None:
            raise InputError("OPslip object can't have felec and N0 both None")

        if p is None:
            machine = self.get_machine_from_parent()
            if machine is None:
                raise InputError("OPslip object can't find machine parent to compute N0")

            p = machine.get_pole_pair_number()

        if self.slip_ref == 1 and self.N0 not in [0, None]:
            raise InputError(
                "Speed and slip values are not consistent: slip_ref=1 and N0 not in [0, None]"
            )
        if self.N0 == 0 and self.slip_ref not in [1, None]:
            raise InputError(
                "Speed and slip values are not consistent: N0=0 and slip_ref not in [1, None]"
            )

        self.N0 = 60 * (1 - self.slip_ref) * self.felec / p

        return self.N0
