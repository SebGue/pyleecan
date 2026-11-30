    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]
        # Creation of curve
        line_dict = dict()
        line_dict["1-2"] = Segment(Z1, Z2)
        line_dict["2-3"] = Arc1(Z2, Z3, -abs(Z2), is_trigo_direction=False)
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Arc1(Z4, Z5, abs(Z5))
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Arc1(Z6, Z7, -abs(Z2), is_trigo_direction=False)
        line_dict["7-8"] = Segment(Z7, Z8)

        # Closing Arc (Rbo)
        line_dict["8-1"] = Arc1(Z8, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["2-7"] = Arc1(Z2, Z7, abs(Z2), is_trigo_direction=True)
        line_dict["7-2"] = Arc1(Z7, Z2, -abs(Z2), is_trigo_direction=False)

        return line_dict
    from numpy import arcsin, exp, pi


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # We compute the point on the tooth, then rotation to get the slot
        # Zxt is the equivalent of point Zx in tooth ref

        # alpha_0 is the angle to rotate Z0 so ||Z1,Z8|| = W4
        alpha_0 = float(arcsin(self.W4 / (2 * Rbo)))

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z1t = Z0 * exp(1j * alpha_0)

        if self.is_outwards():
            Z2t = Z1t + self.H1
            # alpha_1 is the angle of Z3t so ||Z3t,Z6t|| = W3
            alpha_1 = float(arcsin(self.W3 / (2 * abs(Z2t))))
            Z3t = abs(Z2t) * exp(1j * alpha_1)
            Z4t = Z3t + self.H2
        else:  # inward slot
            Z2t = Z1t - self.H1
            # alpha_1 is the angle of Z3t so ||Z3t,Z6t|| = W3
            alpha_1 = float(arcsin(self.W3 / (2 * abs(Z2t))))
            Z3t = abs(Z2t) * exp(1j * alpha_1)
            Z4t = Z3t - self.H2

        point_dict = dict()
        # Rotation to get the slot
        hssp = pi / self.Zs
        point_dict["Z1"] = Z1t * exp(-1j * hssp)
        point_dict["Z2"] = Z2t * exp(-1j * hssp)
        point_dict["Z3"] = Z3t * exp(-1j * hssp)
        point_dict["Z4"] = Z4t * exp(-1j * hssp)
        # symetry
        point_dict["Z5"] = point_dict["Z4"].conjugate()
        point_dict["Z6"] = point_dict["Z3"].conjugate()
        point_dict["Z7"] = point_dict["Z2"].conjugate()
        point_dict["Z8"] = point_dict["Z1"].conjugate()

        return point_dict
    # -*- coding: utf-8 -*-

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        curve_list: list
            A list of 4 Segment and 3 Arc
        """

        line_dict = self._comp_line_dict()

        curve_list = [
            line_dict["1-2"],
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-8"],
        ]
        return [line for line in curve_list if line is not None]
    from numpy import angle, exp, linspace, zeros

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import WIND_LAB, DRAW_PROP_LAB


    def build_geometry_active(self, Nrad, Ntan, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : Complex
            complex for translation (Default value = 0)

        Returns
        -------
        surf_list: list
            List of surface delimiting the winding zone

        """
        # get the name of the lamination
        lam_label = self.parent.get_label()

        point_dict = self._comp_point_coordinate()
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        X = linspace(Z3, Z4, Nrad + 1)

        # Nrad+1 and Ntan+1 because 3 points => 2 zones
        Z = zeros((Nrad + 1, Ntan + 1), dtype=complex)
        for ii in range(Nrad + 1):
            Z[ii][:] = abs(X[ii]) * exp(
                1j * linspace(angle(X[ii]), angle(X[ii].conjugate()), Ntan + 1)
            )

        if self.is_outwards():
            assert abs(Z3) < abs(Z4)
            assert abs(Z6) < abs(Z5)
        assert abs(Z[0][0] - Z3) < 1e-6
        assert abs(Z[Nrad][0] - Z4) < 1e-6
        assert abs(Z[0][Ntan] - Z6) < 1e-6
        assert abs(Z[Nrad][Ntan] - Z5) < 1e-6

        # We go thought the zone by Rad then Tan, starting by (0,0)
        surf_list = list()
        for jj in range(Ntan):  # jj from 0 to Ntan-1
            for ii in range(Nrad):  # ii from 0 to Nrad-1
                Z1 = Z[ii][jj]
                Z2 = Z[ii][jj + 1]
                Z3 = Z[ii + 1][jj + 1]
                Z4 = Z[ii + 1][jj]
                point_ref = (Z1 + Z2 + Z3 + Z4) / 4  # reference point of the surface
                # With one zone the order would be [Z7,Z4,Z5,Z6]
                curve_list = list()
                curve_list.append(Arc1(Z1, Z2, abs(Z1), is_trigo_direction=True))
                curve_list.append(
                    Segment(
                        Z2,
                        Z3,
                        prop_dict={DRAW_PROP_LAB: False},
                    )
                )
                curve_list.append(
                    Arc1(
                        Z3,
                        Z4,
                        -abs(Z3),
                        is_trigo_direction=False,
                        prop_dict={DRAW_PROP_LAB: False},
                    )
                )
                curve_list.append(
                    Segment(
                        Z4,
                        Z1,
                        prop_dict={DRAW_PROP_LAB: jj != 0},
                    )
                )
                surface = SurfLine(
                    line_list=curve_list,
                    label=lam_label
                    + "_"
                    + WIND_LAB
                    + "_R"
                    + str(ii)
                    + "-T"
                    + str(jj)
                    + "-S0",
                    point_ref=point_ref,
                )
                surf_list.append(surface)

        # Correct bottom line for particular case (cf Tests\Validation\Magnetics\test_FEMM_fast_draw.py)
        if Ntan == 2 and Nrad == 1:
            Z2 = point_dict["Z2"]
            Z7 = point_dict["Z7"]
            # Cut Ox- surface
            arc_to_cut = surf_list[0].line_list[0]
            arc1, arc2 = arc_to_cut.split_line(Z1=0, Z2=Z2)
            surf_list[0].line_list = [arc1[0], arc2[0]] + surf_list[0].line_list[1:]
            surf_list[0].line_list[1].prop_dict = {DRAW_PROP_LAB: False}
            # Cut Ox+ surface
            arc_to_cut = surf_list[1].line_list[0]
            arc1, arc2 = arc_to_cut.split_line(Z1=0, Z2=Z7)
            surf_list[1].line_list = [arc1[0], arc2[0]] + surf_list[1].line_list[1:]
            surf_list[1].line_list[0].prop_dict = {DRAW_PROP_LAB: False}

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)
        return surf_list
    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW25 import *


    def check(self):
        """Check that the SlotW25 object is correct

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        None

        Raises
        -------
        S25_W4CheckError
            The teeth are too wide, reduce Zs or W4
        S25_HWCheckError
            The teeth are too wide, reduce Zs, H2 or W3

        """
        Rbo = self.get_Rbo()

        if self.H1 == 0:
            raise S25_W4CheckError("You must have H1>0 (use Slot 24 for H1=0)")
        if self.H2 == 0:
            raise S25_W4CheckError("You must have H2>0 (use Slot 24 for H2=0)")
        if self.W4 == self.W3:
            raise S25_W4CheckError("You must have W4 != W3 (use Slot 24 for W4=W3)")

        if 2 * arcsin(self.W4 / (2 * Rbo)) > 2 * pi / self.Zs:
            raise S25_W4CheckError("The teeth are too wide, reduce Zs or W4")

        if (
            not self.is_outwards()
            and 2 * arcsin(self.W3 / (2 * Rbo - self.H2 - self.H1)) > 2 * pi / self.Zs
        ):
            raise S25_HWCheckError("The teeth are too wide, reduce Zs, H2 or W3")
    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        slot_pitch = 2 * pi / self.Zs

        alpha_4 = float(2 * arcsin(self.W4 / (2 * Rbo)))
        return slot_pitch - alpha_4
    # -*- coding: utf-8 -*-

    from numpy import arcsin, exp


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Rbo = self.get_Rbo()

        if self.is_outwards():
            return abs(Z4) - Rbo
        else:  # inward slot
            return Rbo - abs(Z4)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
