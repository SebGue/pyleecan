    from ....Methods.Simulation.Input import InputError


    def get_felec(self, p=None):
        """Returns the electrical frequency

        Parameters
        ----------
        self : OPdq
            An OPdq object
        p: int
            pole pair number

        Returns
        -------
        felec : float
            Electrical Frequency [Hz]
        """

        if self.felec is not None:
            return self.felec

        # Compute felec if possible
        if self.N0 is None:
            raise InputError("OPdq object can't have felec and N0 both None")

        if p is None:
            machine = self.get_machine_from_parent()
            if machine is None:
                raise InputError("OPdq object can't find machine parent to compute felec")

            p = machine.get_pole_pair_number()

        self.felec = self.N0 * p / 60

        return self.felec
    from numpy import angle, pi


    def get_I0_Phi0(self):
        """Return I0 and Phi0

        Parameters
        ----------
        self : OPdq
            An OPdq object

        Returns
        -------
        I_dict : dict
            Dict with key "I0", "Phi0"
        """
        if self.Id_ref is None or self.Iq_ref is None:
            return {"I0": None, "Phi0": None}
        else:
            Z = self.Id_ref + 1j * self.Iq_ref
            return {"I0": abs(Z), "Phi0": angle(Z) % (2 * pi)}
    def get_Id_Iq(self):
        """Return Id and Iq

        Parameters
        ----------
        self : OPdq
            An OPdq object

        Returns
        -------
        I_dict : dict
            Dict with key "Id", "Iq"
        """

        return {"Id": self.Id_ref, "Iq": self.Iq_ref}
    from ....Methods.Simulation.Input import InputError


    def get_N0(self, p=None):
        """Returns the Rotor speed

        Parameters
        ----------
        self : OPdq
            An OPdq object
        p: int
            pole pair number

        Returns
        -------
        N0 : float
            Rotor speed [rpm]
        """

        if self.N0 is not None:
            return self.N0

        # Compute N0 if possible
        if self.felec is None:
            raise InputError("OPdq object can't have felec and N0 both None")

        if p is None:
            machine = self.get_machine_from_parent()
            if machine is None:
                raise InputError("OPdq object can't find machine parent to compute N0")
            p = machine.get_pole_pair_number()

        self.N0 = self.felec * 60 / p

        return self.N0
