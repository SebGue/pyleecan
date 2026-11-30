    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the surface of all the axial ventilation ducts

        Parameters
        ----------
        self : VentilationTrap
            A VentilationTrap object

        Returns
        -------
        surface: float
            Axial ventilation ducts total surface [m**2]

        """

        self.check()

        return (self.W1 + self.W2) * 0.5 * self.D0
    # -*- coding: utf-8 -*-

    from numpy import exp, pi


    def get_center(self):
        """Return a list of center of the ventilations
        Parameters
        ----------
        self : VentilationTrap
            A VentilationTrap object

        Returns
        -------
        Zc_list: list
            List of list of center complex coordinates

        """

        Zc_list = list()

        for ii in range(self.Zh):
            Zc = (
                (self.H0 + self.D0 / 2.0)
                * exp(1j * self.Alpha0)
                * exp(ii * 1j * 2 * pi / self.Zh)
            )
            Zc_list.append(Zc)

        return Zc_list
