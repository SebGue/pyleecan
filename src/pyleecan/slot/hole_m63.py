    from numpy import sqrt


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()
        point_dict = dict()
        # comp point coordinate (in complex)

        if self.top_flat:
            Z6 = Rbo - self.H1 - 1j * self.W0 / 2
            Z7 = Rbo - self.H1 + 1j * self.W0 / 2
            Z5 = Z6 - self.H0
            Z8 = Z7 - self.H0
            point_dict["Z1"] = Z5
            point_dict["Z2"] = Z6
            point_dict["Z3"] = Z7
            point_dict["Z4"] = Z8
        else:
            Zc1 = ((Rbo - self.H1) ** 2) - ((self.W0 / 2) ** 2)
            Zc = sqrt(Zc1)
            Z3 = Zc + 1j * self.W0 / 2
            Z2 = Zc - 1j * self.W0 / 2
            Z4 = Z3 - self.H0
            Z1 = Z2 - self.H0
            point_dict["Z1"] = Z1
            point_dict["Z2"] = Z2
            point_dict["Z3"] = Z3
            point_dict["Z4"] = Z4

        return point_dict
    from numpy import pi

    from pyleecan.Classes.Arc1 import Arc1
    from pyleecan.Classes.Segment import Segment
    from pyleecan.Classes.SurfLine import SurfLine
    from pyleecan.Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Segment) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
        is_simplified : bool
            True to avoid line superposition

        Returns
        -------
        surf_list: list
            List of SurfLine needed to draw the HoleM63

        """
        Rbo = self.get_Rbo()

        # Get correct label for surfaces
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        mag_label = f"{lam_label}_{HOLEM_LAB}_R{R_id}-"
        vent_label = f"{lam_label}_{surf_type}_R{R_id}-"
        point_dict = self._comp_point_coordinate()

        surf_list = list()
        # Create all the surfaces for all the case

        # Get all the points
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        # surface
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        if self.top_flat:
            curve_list.append(Segment(Z2, Z3))
        else:
            curve_list.append(
                Arc1(
                    begin=Z2,
                    end=Z3,
                    radius=(Rbo - self.H1),
                    is_trigo_direction=True,
                )
            )
        curve_list.append(Segment(Z3, Z4))
        curve_list.append(Segment(Z4, Z1))

        point_ref = (Z3 + Z1) / 2
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Create the surface list by selecting the correct ones
        surf_list = list()
        if self.magnet_0 is None:
            S1.label = vent_label + "T0-S0"
            surf_list = [S1]
        else:
            S1.label = mag_label + "T0-S0"
            surf_list = [S1]

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM63 import *
    from numpy import sqrt


    def check(self):
        """Check that the HoleM63 object is correct

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        None

        Raises
        _______
        S63_WCheckError
        """

        # Check that everything is set
        if self.W0 is None:
            raise S63_NoneError("You must set W0 !")
        elif self.H0 is None:
            raise S63_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S63_NoneError("You must set H1 !")
    from numpy import pi
    from ....Classes.Segment import Segment
    from pyleecan.Classes.Arc1 import Arc1
    from pyleecan.Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM63
            a HoleM63 object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        # Comp magnet
        point_dict = self._comp_point_coordinate()
        Rbo = self.get_Rbo()

        mag_dict = dict()
        S0 = Segment(begin=point_dict["Z4"], end=point_dict["Z1"])
        mag_dict["magnet_0"] = S0.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    # -*- coding: utf-8 -*-

    from numpy import abs


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]
        """
        point_dict = self._comp_point_coordinate()
        Rbo = self.get_Rbo()

        if self.top_flat:
            Rmax = abs(point_dict["Z2"])
            Rmin = abs((point_dict["Z1"] + point_dict["Z4"]) / 2)

        else:
            Rmax = Rbo - self.H1
            Rmin = abs((point_dict["Z1"] + point_dict["Z4"]) / 2)
        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-

    from numpy import sqrt, arctan, sin, arcsin


    def comp_surface(self):
        """Compute the surface of the Hole

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        S: float
            Surface of the Hole. [m**2]

        """
        if self.top_flat:
            return self.H0 * self.W0

        else:
            Rbo = self.get_Rbo()
            alpha = 2 * arcsin((self.W0 / 2) / (Rbo - self.H1))

            return self.H0 * self.W0 + (((Rbo - self.H1) ** 2) * (alpha - sin(alpha)) / 2)
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index != 0:
            raise Exception("Only one magnet for HoleM63")
        if self.magnet_0 is not None:
            return self.comp_surface()  # Full magnet, no air
        return 0
    def has_magnet(self):
        """Return if the Hole has magnets

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        has_magnet : bool
            True if the magnets are not None
        """

        return self.magnet_0 is not None
