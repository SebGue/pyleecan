    # -*- coding: utf-8 -*-
    from numpy import pi
    from ....Classes.LamSquirrelCage import LamSquirrelCage
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB, update_RTS_index


    def build_geometry(self, sym=1, alpha=0, delta=0, is_circular_radius=False):
        """Build geometry of the LamSquirrelCage

        Parameters
        ----------
        self : LamSquirrelCageMag
            A LamSquirrelCageMag Object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_circular_radius : bool
            True to add surfaces to "close" the Lamination radii

        Returns
        -------
        surf_list: list
            list of surfaces

        """

        # Lamination label
        if self.is_stator:
            label = "Lamination_Stator"
        else:
            label = "Lamination_Rotor"

        surf_list = LamSquirrelCage.build_geometry(
            self, sym=sym, is_circular_radius=is_circular_radius, alpha=alpha, delta=delta
        )

        # Holes surface(s)
        for hole in self.get_hole_list():
            Zh = hole.Zh
            assert (Zh % sym) == 0, (
                "ERROR, Wrong symmetry for "
                + label
                + " "
                + str(Zh)
                + " holes and sym="
                + str(sym)
            )  # For now only
            angle = 2 * pi / Zh
            # Create the first hole surface(s)
            surf_hole = hole.build_geometry(alpha=pi / Zh)

            hole_surf_list = list()
            # Copy the hole for Zh / sym
            for ii in range(Zh // sym):
                for surf in surf_hole:
                    new_surf = type(surf)(init_dict=surf.as_dict())
                    new_surf.label = update_RTS_index(label=new_surf.label, S_id=ii)
                    new_surf.rotate(ii * angle)
                    hole_surf_list.append(new_surf)

        # Apply the transformations
        for surf in hole_surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        surf_list.extend(hole_surf_list)
        return surf_list
    # -*- coding: utf-8 -*-

    from ....Classes.CondType21 import CondType21
    from ....Classes.LamSquirrelCage import LamSquirrelCage


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self : LamSquirrelCageMag
            A LamSquirrelCageMag object

        Returns
        -------
        None

        Raises
        _______
        SCC_NotARotor
            A LamSquirrelCage Lamination can't be a stator
        SCC_WrongCond
            A LamSquirrelCage's conductor must be a type 2_1
        """

        LamSquirrelCage.check(self)

        # Check p
        p = self.winding.p
        assert len(self.hole) > 1
        for hole in self.hole:
            assert hole.Zh / 2 == p
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.LamSlotWind import LamSlotWind


    def comp_surfaces(self):
        """Compute the Lamination surfaces

        Parameters
        ----------
        self : LamSquirrelCageMag
            A LamSquirrelCageMag object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Smag, Shole) [m**2]

        """

        S_dict = LamSlotWind.comp_surfaces(self)

        # hole surface
        Shole = 0
        Smag = 0
        for hole in self.hole:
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
    def get_hole_list(self):
        """Return the list of all the holes

        Parameters
        ----------
        self : LamSquirrelCageMag
            A LamSquirrelCageMag object

        Returns
        -------
        hole_list : [Hole]
            List of all the holes
        """
        if self.hole is None:
            self.hole = list()
        return self.hole
