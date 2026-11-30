    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface(self):
        """Compute the surface of all the axial ventilation ducts

        Parameters
        ----------
        self : VentilationPolar
            A VentilationPolar object

        Returns
        -------
        surface: float
            Axial ventilation ducts total surface [m**2]

        """

        self.check()

        return pi * ((self.H0 + self.D0) ** 2 - self.H0**2) / (2 * pi / self.W1)
    # -*- coding: utf-8 -*-

    from numpy import exp, pi


    def get_center(self):
        """Return a list of the center of the ventilations

        Parameters
        ----------
        self : VentilationPolar
            A VentilationPolar object

        Returns
        -------
        Zc_list: list
            List of list of center complex coordinates

        """

        Zc_list = list()

        for ii in range(self.Zh):
            Zc = self.H0 + (self.D0 / 2.0) * exp(1j * self.Alpha0) * exp(
                1j * 2 * pi / self.Zh
            )
            Zc_list.append(Zc)

        return Zc_list
