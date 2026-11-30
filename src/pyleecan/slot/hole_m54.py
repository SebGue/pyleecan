    from numpy import abs as np_abs


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the hole [m]

        """

        Rext = self.get_Rext()

        surf_list = self.build_geometry()
        point_list = list()
        for curve in surf_list[0].line_list:
            point_list.extend(curve.discretize())

        Rmax = max([np_abs(point) for point in point_list])
        Rmin = Rext - self.H0 - self.H1
        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_surface(self):
        """Compute the complete surface of the Hole

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object

        Returns
        -------
        S: float
            Surface of the Hole [m**2]

        """

        Sint = pi * self.R1**2
        Sext = pi * (self.R1 + self.H1) ** 2
        Sarc = (Sext - Sint) * (self.W0 / (2 * pi))

        return Sarc + pi * (self.H1 / 2) ** 2
