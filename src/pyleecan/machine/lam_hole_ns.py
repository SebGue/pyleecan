    from numpy import gcd


    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : LamHoleNS
            A LamHoleNS object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        p = self.get_pole_pair_number()

        nb_list = [p]
        # account for notches and bore
        if self.notch is not None:
            for notch in self.notch:
                nb_list.append(notch.comp_periodicity_spatial()[0])

        if self.bore:
            nb_list.append(self.bore.comp_periodicity_spatial()[0])
        if self.yoke:
            nb_list.append(self.yoke.comp_periodicity_spatial()[0])

        # compute the gcd of the list
        if len(nb_list) == 1:
            per_a = nb_list[0]
        else:
            per_a = gcd(nb_list[0], nb_list[1])
            for ii in range(2, len(nb_list)):
                per_a = gcd(per_a, nb_list[ii])
        is_antiper_a = False

        # Account for duct periodicity
        per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)
        per_a = int(per_a)

        return per_a, is_antiper_a
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.LamH import LamH


    def comp_surfaces(self):
        """Compute the Lamination surfaces

        Parameters
        ----------
        self : LamHoleNS
            A LamHoleNS object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Smag, Shole) [m**2]

        """

        S_dict = LamH.comp_surfaces(self)

        # Magnets are counted twice (Zh = 2*p for both north and south)
        S_dict["Smag"] = S_dict["Smag"] / 2
        S_dict["Shole"] = S_dict["Shole"] / 2
        S_dict["Slam"] += S_dict["Shole"]
        S_dict["Steeth"] += S_dict["Shole"]

        return S_dict
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.LamH import LamH


    def comp_volumes(self):
        """Compute the Lamination volumes

        Parameters
        ----------
        self : LamHoleNS
            A LamHoleNS object

        Returns
        -------
        V_dict: dict
            Lamination volume dictionary (Vlam, Vvent, Vmag, Vhole) [m**3]

        """

        V_dict = LamH.comp_volumes(self)

        # Magnets are counted twice (Zh = 2*p for both north and south)
        V_dict["Vmag"] = V_dict["Vmag"] / 2
        V_dict["Vhole"] = V_dict["Vhole"] / 2

        return V_dict
    def get_hole_list(self):
        """Return the list of all the holes (North and South)

        Parameters
        ----------
        self : LamHoleNS
            A LamHoleNS object

        Returns
        -------
        hole_list : [Hole]
            List of all the holes (North and South)
        """
        hole_list = list()
        hole_list.extend(self.hole_north)
        hole_list.extend(self.hole_south)

        return hole_list
