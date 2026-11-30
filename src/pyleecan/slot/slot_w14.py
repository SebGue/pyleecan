    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """

        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]

        # Compute area of triangle Z5,Z6
        S1 = abs(Z6.imag) * abs(Z5.real - Z4.real) / 2
        S2 = (abs(Z6.imag) + abs(Z7.imag)) * abs(Z7.real - Z6.real) / 2

        if self.is_outwards():
            return (S1 + S2) * 2
        else:
            return (S2 - S1) * 2
    # -*- coding: utf-8 -*-

    from numpy import arcsin, cos, pi, sin


    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """
        H1 = self.get_H1()
        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z7 = point_dict["Z7"]
        W1 = abs(Z7.imag) * 2

        S1 = (W1 + self.W0) * H1 / 2
        S0 = self.W0 * self.H0

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        # Selection type Wedge
        if self.wedge_type == 0:
            if self.is_outwards():
                return S1 + S0 - Sarc
            else:
                return S1 + S0 + Sarc

        if self.wedge_type == 1:
            if self.is_outwards():
                return S0 - Sarc
            else:
                return S0 + Sarc
    # -*- coding: utf-8 -*-

    from numpy import arcsin, cos, pi, sin


    def comp_surface_wedge(self):
        """Compute the Slot wedge surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        S: float
            Slot wedge surface [m**2]

        """
        # Selection type Wedge
        if self.wedge_type == 0:
            return self.comp_surface_opening()

        if self.wedge_type == 1:
            H1 = self.get_H1()
            point_dict = self._comp_point_coordinate()
            Z7 = point_dict["Z7"]
            W1 = abs(Z7.imag) * 2

            return (W1 + self.W0) * H1 / 2
    # -*- coding: utf-8 -*-
    from numpy import arcsin, cos, exp, pi, sin, tan
    from pyleecan.Functions.Geometry.inter_line_line import inter_line_line


    def get_H1(self):
        """Return H1 in [m]

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        H1: float
            H1 in [m]

        """

        # H1 in rad
        if self.H1_is_rad:
            Rbo = self.get_Rbo()
            hssp = pi / self.Zs

            # alpha is the angle to rotate P0 so ||P1,P9|| = W0
            alpha = arcsin(self.W0 / (2 * Rbo))
            Harc = float(Rbo * (1 - cos(alpha)))

            Z1 = Rbo * exp(-1j * alpha)
            if self.is_outwards():
                R1 = Rbo - Harc + self.H0
                Z2 = Z1 + self.H0
            else:
                R1 = Rbo - Harc - self.H0
                Z2 = Z1 - self.H0

            Z3 = R1 + 1j * (self.W3 / 2 - R1 * sin(hssp)) / cos(hssp)

            # Z3t is Z3 in tooth ref
            Z3t = Z3 * exp(1j * hssp)
            if self.is_outwards():
                Z4t = Z3t + self.H3
            else:
                Z4t = Z3t - self.H3

            Z4 = Z4t * exp(-1j * hssp)
            # ending calcul slot point

            Zop = 0.5 * tan(self.H1)

            if self.is_outwards():
                Zc2 = Z2 - 0.5 * 1j + Zop
            else:
                Zc2 = Z2 - 0.5 * 1j - Zop

            ZiH = inter_line_line(Z3, Z4, Z2, Zc2)
            ZiH = ZiH[0]

            if self.is_outwards():
                H1 = abs(ZiH - Z3)
            else:
                H1 = abs(Z3 - ZiH)
            return H1  # convertion to m

        else:  # H1 in m
            return self.H1
