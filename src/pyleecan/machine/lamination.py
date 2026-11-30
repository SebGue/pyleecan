    # -*- coding: utf-8 -*-


    def comp_masses(self):
        """Compute the masses of the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        M_dict: dict
            Lamination mass dictionary (Mtot, Mlam, Mteeth, Myoke) [kg]

        """
        rho = self.mat_type.struct.rho
        V_dict = self.comp_volumes()

        M_dict = dict()
        M_dict["Myoke"] = V_dict["Vyoke"] * self.Kf1 * rho
        M_dict["Mteeth"] = V_dict["Vteeth"] * self.Kf1 * rho
        M_dict["Mlam"] = V_dict["Vlam"] * self.Kf1 * rho
        M_dict["Mtot"] = M_dict["Mlam"]

        return M_dict
    # -*- coding: utf-8 -*-

    from ....Classes.OutGeoLam import OutGeoLam


    def comp_output_geo(self):
        """Compute the main geometry output

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        output: OutGeoLam
            Main geometry output of the lamintion

        """

        output = OutGeoLam()
        output.name_phase = self.get_name_phase()
        output.BH_curve = self.mat_type.mag.get_BH()

        return output
    from math import gcd


    def comp_periodicity_duct_spatial(self, per_a, is_antiper_a):
        """Compute the periodity of the axial cooling ducts

        Parameters
        ----------
        self : Lamination
            A Lamination object
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities

        Returns
        -------
        per_a : int
            Spatial periodicity of the lamination including ducts
        is_antiper_a : bool
            Spatial antiperidicity of the lamination including ducts
        """

        # No duct => no impact on sym
        if self.axial_vent in [None, list()]:
            self.axial_vent = list()
            return per_a, is_antiper_a

        # Compute duct periodicity
        per_d = self.axial_vent[0].Zh
        for duct in self.axial_vent[1:]:
            per_d = int(gcd(per_d, duct.Zh))

        # "Merge" lamination and duct periodicity
        if is_antiper_a:
            per = int(gcd(per_d, per_a * 2))
            if per == per_a * 2:  # No impact of vent
                pass
            elif per == per_a:  # Anti per removed
                is_antiper_a = False
            elif per_a % per == 0:
                per_a = per
                is_antiper_a = False
            elif per % 2 == 0:
                per_a = int(per / 2)
                is_antiper_a = True
            else:
                per_a = per
                is_antiper_a = False
        else:
            per_a = int(gcd(per_d, per_a))

        # if hasattr(self, "get_Zs") and hasattr(self, "get_pole_pair_number"):
        #     Zs = self.get_Zs()
        #     p = self.get_pole_pair_number()
        #     if per_a == 1:
        #         is_antiper_a = bool(Zs % 2 == 0)
        #     else:
        #         is_antiper_a = bool(Zs / p % 2 == 0)

        return per_a, is_antiper_a
    from numpy import gcd


    def comp_periodicity_geo(self):
        """Compute the geometric periodicity factor of the lamination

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

        if hasattr(self, "get_Zs"):
            Zs = self.get_Zs()

            nb_list = [Zs]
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

            nb_list.pop(0)
            is_antiper_a = False

            # Account for duct periodicity
            per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)
            per_a = int(per_a)

        else:
            per_a = None
            is_antiper_a = False

        return per_a, is_antiper_a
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
