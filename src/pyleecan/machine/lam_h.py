    from numpy import pi


    def comp_angle_d_axis(self):
        """Compute the angle between the X axis and the first d+ axis
        By convention a "Tooth" is centered on the X axis
        By convention the first magnet is +

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        p = self.get_pole_pair_number()
        if self.has_magnet():
            return pi / p / 2
        else:
            return 0
    # -*- coding: utf-8 -*-


    def comp_height_yoke(self):
        """Compute the yoke height

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        Hy: float
            yoke height [m]

        """

        if self.is_internal:
            R = self.Rext
        else:
            R = self.Rint

        # The yoke is define the greater cylinder without holes
        for hole in self.get_hole_list():
            (Rmin, Rmax) = hole.comp_radius()
            if self.is_internal:
                R = min(R, Rmin)
            else:
                R = max(R, Rmax)

        if self.is_internal:
            return R - self.Rint
        else:
            return self.Rext - R
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.Lamination import Lamination


    def comp_masses(self):
        """Compute the Lamination masses

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        M_dict: dict
            Lamination mass dictionary (Mtot, Mlam, Mmag) [kg]

        """

        M_dict = Lamination.comp_masses(self)

        Mmag = 0
        for hole in self.get_hole_list():
            if hole.has_magnet():
                Mmag += hole.Zh * hole.comp_mass_magnets()

        M_dict["Mmag"] = Mmag
        M_dict["Mtot"] += Mmag

        return M_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Hole import Hole


    def comp_radius_mid_yoke(self):
        """Compute the Lamination middle of the yoke radius

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        Ry: float
            middle of the yoke radius [m]

        """

        Rmin = self.Rext
        Rmax = self.Rint
        for hole in self.get_hole_list():
            if type(hole) is not Hole:
                (Rmin_hole, Rmax_hole) = hole.comp_radius()
                Rmin = min(Rmin, Rmin_hole)
                Rmax = max(Rmax, Rmax_hole)
        if self.is_internal:
            return (self.Rint + Rmin) / 2
        else:
            return (self.Rext + Rmax) / 2
