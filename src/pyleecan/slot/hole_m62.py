    from numpy import exp, pi, cos, sin, tan, angle, sqrt
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()
        point_dict = dict()
        # comp point coordinate (in complex)
        if self.W0_is_rad:
            Z1 = (Rbo - self.H1 - self.H0) * exp(-1j * self.W0 / 2)
            Z2 = (Rbo - self.H1) * exp(-1j * self.W0 / 2)
            Z3 = (Rbo - self.H1) * exp(1j * self.W0 / 2)
            Z4 = (Rbo - self.H1 - self.H0) * exp(1j * self.W0 / 2)
            point_dict["Z1"] = Z1
            point_dict["Z2"] = Z2
            point_dict["Z3"] = Z3
            point_dict["Z4"] = Z4

        else:
            Zc1 = ((Rbo - self.H1) ** 2) - ((self.W0 / 2) ** 2)
            Zc = sqrt(Zc1)

            Z7 = Zc + 1j * self.W0 / 2
            Z6 = Zc - 1j * self.W0 / 2
            Z8 = Z7 - self.H0
            Z5 = Z6 - self.H0
            point_dict["Z1"] = Z5
            point_dict["Z2"] = Z6
            point_dict["Z3"] = Z7
            point_dict["Z4"] = Z8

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
        self : HoleM62
            A HoleM62 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
        is_simplified : bool
            True to avoid line superposition

        Returns
        -------
        surf_list: list
            List of SurfLine needed to draw the HoleM58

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

        # surface Hole Radial
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(
            Arc1(
                begin=Z2,
                end=Z3,
                radius=Rbo - self.H1,
                is_trigo_direction=True,
            )
        )
        curve_list.append(Segment(Z3, Z4))
        curve_list.append(
            Arc1(
                begin=Z4,
                end=Z1,
                radius=-(abs(Z1)),
                is_trigo_direction=False,
            )
        )
        point_ref = (Z3 + Z1) / 2
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Create the surface list by selecting the correct ones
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
    from ....Methods.Slot.HoleM62 import *
    from numpy import sqrt


    def check(self):
        """Check that the HoleM62 object is correct

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        None

        Raises
        _______
        S62_WCheckError
        """

        # Check that everything is set
        if self.W0 is None:
            raise S62_NoneError("You must set W0 !")
        elif self.H0 is None:
            raise S62_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S62_NoneError("You must set H1 !")
    from numpy import pi
    from ....Classes.Segment import Segment
    from pyleecan.Classes.Arc1 import Arc1


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM62
            a HoleM62 object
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

        S0 = Arc1(
            begin=point_dict["Z2"],
            end=point_dict["Z3"],
            radius=Rbo - self.H1,
            is_trigo_direction=True,
        )
        mag_dict["magnet_0"] = S0.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    # -*- coding: utf-8 -*-

    from numpy import abs

    from pyleecan.Classes.Arc1 import Arc1


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]
        """

        Rbo = self.get_Rbo()

        Rmax = Rbo - self.H1

        if not self.W0_is_rad:
            point_dict = self._comp_point_coordinate()
            Rmin = abs(point_dict["Z1"])
        else:
            Rmin = Rbo - self.H1 - self.H0

        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-

    from numpy import exp, pi, tan, arctan, sin, sqrt, arcsin


    def comp_surface(self):
        """Compute the surface of the Hole

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        S: float
            Surface of the Hole. [m**2]

        """
        Rbo = self.get_Rbo()
        if self.W0_is_rad:  # Polar Arc
            return (
                self.W0 * (Rbo - self.H1) ** 2 / 2
                - self.W0 * (Rbo - self.H1 - self.H0) ** 2 / 2
            )

        else:  # Parallel side
            Rbo = self.get_Rbo()
            # Top surface
            alpha = 2 * arcsin((self.W0 / 2) / (Rbo - self.H1))
            Stop = ((Rbo - self.H1) ** 2) * (alpha - sin(alpha)) / 2

            # Bottom surface
            point_dict = self._comp_point_coordinate()
            Z1 = point_dict["Z1"]
            R1 = abs(Z1)
            alpha = 2 * arcsin((self.W0 / 2) / R1)
            Sbot = R1**2 * (alpha - sin(alpha)) / 2

            return self.H0 * self.W0 + Stop - Sbot
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index != 0:
            raise Exception("Only one magnet for HoleM62")
        if self.magnet_0 is not None:
            return self.comp_surface()  # Full magnet, no air
        return 0
    def has_magnet(self):
        """Return if the Hole has magnets

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        has_magnet : bool
            True if the magnets are not None
        """

        return self.magnet_0 is not None
