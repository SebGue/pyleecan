    from numpy import gcd


    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : lamination
            A lamination object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        if hasattr(self, "get_Zs") and hasattr(self, "get_pole_pair_number"):
            Zs = self.get_Zs()
            p = self.get_pole_pair_number()

            nb_list = [p, Zs]
            # account for notches and bore
            if self.notch is not None:
                for notch in self.notch:
                    nb_list.append(notch.comp_periodicity_spatial()[0])

            if self.bore:
                nb_list.append(self.bore.comp_periodicity_spatial()[0])
            if self.yoke:
                nb_list.append(self.yoke.comp_periodicity_spatial()[0])

            # compute the gcd of the list
            per_a = gcd(nb_list[0], nb_list[1])
            for ii in range(2, len(nb_list)):
                per_a = gcd(per_a, nb_list[ii])

            nb_list.pop(0)
            is_antiper_a = all([nb / per_a % 2 == 0 for nb in nb_list])

            # Account for duct periodicity
            per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)
            per_a = int(per_a)

        else:
            per_a = None
            is_antiper_a = False

        return per_a, is_antiper_a
    from numpy import exp, pi
    from ....Classes.Arc import Arc


    def comp_point_ref(self, sym=1):
        """Compute coordinates of a point in the lamination
        to assign property in FEA software
        Account for slot, notches and ventilations (TODO)

        Parameters
        ----------
        self : Lamination
            Lamination Object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        point_ref : complex
            Reference point of the lamination

        """

        Rref = self.comp_radius_mid_yoke()

        # Find a radius that doesn't match any ventilation
        if self.axial_vent not in [None, list()]:
            R1, R2 = Rref, Rref
            for vent in self.axial_vent:
                (Rmin, Rmax) = vent.comp_radius()
                R1 = min(R1, Rmin)
                R2 = max(R2, Rmax)
            if self.is_internal:
                Rref = (self.Rint + R1) / 2
            else:
                Rref = (self.Rext + R2) / 2

        # Find an angle without notches on the yoke
        if not self.has_notch(is_bore=False):
            angle = pi / sym
        else:
            yoke_desc_list = self.build_radius_desc(sym=sym, is_bore=False)
            ii = 0
            while (
                ii < len(yoke_desc_list)
                and yoke_desc_list[ii]["label"] != "Radius"
                and (yoke_desc_list[ii]["begin_angle"] < yoke_desc_list[ii]["end_angle"])
            ):
                ii += 1
            angle = (
                yoke_desc_list[ii]["begin_angle"] + yoke_desc_list[ii]["end_angle"]
            ) / 2

        return Rref * exp(1j * angle)
    # -*- coding: utf-8 -*-


    def comp_radius_mec(self):
        """Compute the mechanical radius of the Lamination [m]

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Rmec: float
            Mechanical radius [m]

        """

        if self.is_internal:
            return self.Rext
        else:
            return self.Rint
    def comp_radius_mid_yoke(self):
        """Compute the Lamination middle of the yoke radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Ry: float
            middle of the yoke radius [m]

        """

        Hyoke = self.comp_height_yoke()
        if self.is_internal:
            return self.Rint + Hyoke / 2
        else:
            return self.Rext - Hyoke / 2
