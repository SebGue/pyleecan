    from numpy import sqrt


    def get_Jrms(self):
        """Return the stator current density rms value

        Parameters
        ----------
        self : OutElec
            an OutElec object

        Returns
        -------
        Jrms: float
            stator current density rms value [A/m^2]
        """

        if self.Jrms is None:
            output = self.parent
            machine = output.simu.machine

            Swire = machine.stator.winding.conductor.comp_surface_active()
            Npcp = machine.stator.winding.Npcp

            Idq_dict = self.OP.get_Id_Iq()

            self.Jrms = sqrt(Idq_dict["Id"] ** 2 + Idq_dict["Iq"] ** 2) / (Swire * Npcp)

        return self.Jrms
    from numpy import ones


    def get_Nr(self, Time=None):
        """Create speed in function of time vector Nr

        Parameters
        ----------
        self : OutElec
            An OutElec object
        Time : Data
            a time axis (SciDataTool Data object)

        Returns
        -------
        Nr: ndarray
            speed in function of time
        """

        if Time is None:
            if self.axes_dict is not None and "time" in self.axes_dict:
                Time = self.axes_dict["time"]
            else:
                raise Exception('You must define "time" property before calling get_Nr')

        if self.OP.get_N0() is None:
            raise Exception('You must define "N0" before calling get_Nr')

        # Same speed for every timestep
        Nr = self.OP.get_N0() * ones(Time.get_length(is_smallestperiod=True))

        return Nr
