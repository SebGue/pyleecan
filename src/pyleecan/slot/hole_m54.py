    from numpy import pi, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rext = self.get_Rext()

        # Compute point coordinates
        Zc0 = Rext - self.H0 + self.R1
        Z0 = Rext - self.H0
        Z1 = (self.R1 * exp(1j * (-pi + self.W0 / 2))) + Zc0
        Z2 = (self.R1 * exp(1j * (pi - self.W0 / 2))) + Zc0
        Z4 = ((self.R1 + self.H1) * exp(1j * (-pi + self.W0 / 2))) + Zc0
        Z3 = ((self.R1 + self.H1) * exp(1j * (pi - self.W0 / 2))) + Zc0

        point_dict = dict()
        point_dict["Z0"] = Z0
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Zc0"] = Zc0

        return point_dict
    from numpy import pi, exp

    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Arc) needed to plot the Hole.
        The ending point of a curve is the starting point of the next curve in the
        list

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
        is_simplified : bool
           True to avoid line superposition

        Returns
        -------
        surf_list : list
            List of Air Surface on the slot

        """

        # Get correct label for surfaces
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        vent_label = lam_label + "_" + surf_type + "_R" + str(R_id) + "-"

        Rext = self.get_Rext()
        # Get all the points
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        surf_list = list()
        curve_list = list()
        curve_list.append(Arc1(begin=Z1, end=Z2, radius=-self.R1, is_trigo_direction=False))
        curve_list.append(Arc3(begin=Z2, end=Z3, is_trigo_direction=True))
        curve_list.append(Arc1(begin=Z3, end=Z4, radius=self.R1 + self.H1))
        curve_list.append(Arc3(begin=Z4, end=Z1, is_trigo_direction=True))

        Zref = Rext - self.H0 - self.H1 / 2
        surf_list.append(
            SurfLine(line_list=curve_list, label=vent_label + "T0-S0", point_ref=Zref)
        )

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
