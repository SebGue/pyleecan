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
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.Lamination import Lamination


    def comp_surfaces(self):
        """Compute the Lamination surfaces

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Smag, Shole) [m**2]

        """

        S_dict = Lamination.comp_surfaces(self)

        # hole surface
        Shole = 0
        Smag = 0
        for hole in self.get_hole_list():
            Shole += hole.Zh * hole.comp_surface()
            if hole.has_magnet():
                Smag += hole.Zh * hole.comp_surface_magnets()

        Ryoke = self.get_Ryoke()
        Hyoke = self.comp_height_yoke()
        if self.is_internal:
            S_dict["Syoke"] = pi * ((Ryoke + Hyoke) ** 2 - Ryoke**2) - S_dict["Svent"]
        else:
            S_dict["Syoke"] = pi * (Ryoke**2 - (Ryoke - Hyoke) ** 2) - S_dict["Svent"]

        S_dict["Smag"] = Smag
        S_dict["Shole"] = Shole
        S_dict["Slam"] -= Shole  # the magnet surface in included in the hole one
        S_dict["Steeth"] = S_dict["Slam"] - S_dict["Syoke"]

        return S_dict
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.Lamination import Lamination


    def comp_volumes(self):
        """Compute the Lamination volumes

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        V_dict: dict
            Lamination volume dictionary (Vlam, Vvent, Vmag, Vhole) [m**3]

        """

        V_dict = Lamination.comp_volumes(self)
        Lt = self.comp_length()

        Vhole = 0
        Vmag = 0
        for hole in self.get_hole_list():
            Vhole += hole.Zh * hole.comp_surface() * Lt
            if hole.has_magnet():
                Vmag += hole.Zh * hole.comp_volume_magnets()

        V_dict["Vmag"] = Vmag
        V_dict["Vhole"] = Vhole

        return V_dict
    def get_pole_pair_number(self):
        """Return the number of pair of pole of the Lamination

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        p: int
            Number of pair of pole

        """

        hole_list = self.get_hole_list()
        if len(hole_list) > 0:
            return hole_list[0].Zh // 2
        else:
            return None
    def get_Zs(self):
        """Return the number of holes in the lamination

        Parameters
        ----------
        self : LamH
            A LamH object

        Returns
        -------
        p: int
            Number of pair of pole

        """

        return self.get_pole_pair_number() * 2
