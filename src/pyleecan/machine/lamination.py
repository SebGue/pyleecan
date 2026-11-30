    # -*- coding: utf-8 -*-

    from ....Methods.Machine.Lamination import *


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self :
            A Lamination object

        Returns
        -------
        None

        Raises
        _______
        LC_VentYokeIn
            The ventilation ducts cross the yoke internal radius
        LC_VentYokeOut
            The ventilation ducts cross the yoke external radius
        LC_RadiusError
            The internal radius is greater than the external one


        """

        if self.Rint > self.Rext:
            raise LC_RadiusError("The internal radius is greater than the " "external one")

        for vent in self.axial_vent:
            vent.check()

            # The ventilation duct must be on the yoke
            if vent.Zh > 0:
                if self.is_internal:
                    Rin = self.Rint
                    Rout = self.Rint + self.comp_height_yoke()
                else:
                    Rin = self.Rint + self.comp_height_yoke()
                    Rout = self.Rext

                (Rmin, Rmax) = vent.comp_radius()

                if Rmin < Rin:
                    raise LC_VentYokeIn(
                        "The ventilation ducts cross the yoke " "internal radius"
                    )
                if Rmax > Rout:
                    raise LC_VentYokeOut(
                        "The ventilation ducts cross the yoke " "external radius"
                    )
    from numpy import pi


    def comp_angle_q_axis(self):
        """Compute the angle between the X axis and the first q+ axis
        By convention a "Tooth" is centered on the X axis
        By convention the first magnet is +

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        q_angle = self.comp_angle_d_axis()
        p = self.get_pole_pair_number()
        return q_angle + pi / p / 2
    # -*- coding: utf-8 -*-


    def comp_height_yoke(self):
        """Compute the yoke height

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Hy: float
            yoke height [m]

        """
        return self.Rext - self.Rint
    # -*- coding: utf-8 -*-


    def comp_length(self):
        """Compute the total length of the Lamination (including radial
        ventilations duct)

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Lt: float
            Total Lenght of the Lamination [m]

        """
        if self.Nrvd is None or self.Wrvd is None:
            return self.L1
        else:
            return self.L1 + self.Nrvd * self.Wrvd
