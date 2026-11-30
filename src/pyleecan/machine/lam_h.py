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
