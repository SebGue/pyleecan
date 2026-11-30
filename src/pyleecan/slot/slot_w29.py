    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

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
        Z9 = point_dict["Z9"]
        Z10 = point_dict["Z10"]
        Z11 = point_dict["Z11"]
        Z12 = point_dict["Z12"]

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None

        if self.W0 != self.W1:
            line_dict["2-3"] = Segment(Z2, Z3)
        else:
            line_dict["2-3"] = None

        if self.H1 > 0:
            line_dict["3-4"] = Segment(Z3, Z4)
        else:
            line_dict["3-4"] = None
        if self.W1 != self.W2:
            line_dict["4-5"] = Segment(Z4, Z5)
        else:
            line_dict["4-5"] = None
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        line_dict["7-8"] = Segment(Z7, Z8)
        if self.W1 != self.W2:
            line_dict["8-9"] = Segment(Z8, Z9)
        else:
            line_dict["8-9"] = None
        if self.H1 > 0:
            line_dict["9-10"] = Segment(Z9, Z10)
        else:
            line_dict["9-10"] = None

        if self.W0 != self.W1:
            line_dict["10-11"] = Segment(Z10, Z11)
        else:
            line_dict["10-11"] = None

        if self.H0 > 0:
            line_dict["11-12"] = Segment(Z11, Z12)
        else:
            line_dict["11-12"] = None

        # Closing Arc (Rbo)
        line_dict["12-1"] = Arc1(Z12, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["4-9"] = Segment(Z4, Z9)
        line_dict["9-4"] = Segment(Z9, Z4)

        line_dict["11-2"] = Segment(Z11, Z2)
        line_dict["2-11"] = Segment(Z2, Z11)

        return line_dict
    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z12|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))

        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 + self.H1
            Z5 = Z4 - (self.W2 - self.W1) * 1j / 2.0
            Z6 = Z5 + self.H2
        else:
            Z2 = Z1 - self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 - self.H1
            Z5 = Z4 - (self.W2 - self.W1) * 1j / 2.0
            Z6 = Z5 - self.H2

        point_dict = dict()

        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        # symetry
        point_dict["Z7"] = Z6.conjugate()
        point_dict["Z8"] = Z5.conjugate()
        point_dict["Z9"] = Z4.conjugate()
        point_dict["Z10"] = Z3.conjugate()
        point_dict["Z11"] = Z2.conjugate()
        point_dict["Z12"] = Z1.conjugate()
        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        curve_list: list
            A list of 11 Segment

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
            line_dict["8-9"],
            line_dict["9-10"],
            line_dict["10-11"],
            line_dict["11-12"],
        ]
        return [line for line in curve_list if line is not None]
    from numpy import zeros, linspace

    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import WIND_LAB, DRAW_PROP_LAB


    def build_geometry_active(self, Nrad, Ntan, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object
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
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]

        X = linspace(Z5, Z6, Nrad + 1)

        # Nrad+1 and Ntan+1 because 3 points => 2 zones
        Z = zeros((Nrad + 1, Ntan + 1), dtype=complex)
        for ii in range(Nrad + 1):
            Z[ii][:] = linspace(X[ii], X[ii].conjugate(), Ntan + 1)

        assert Z[0][0] == Z5
        assert Z[Nrad][0] == Z6
        assert Z[0][Ntan] == Z8
        assert Z[Nrad][Ntan] == Z7
        Z_8 = Z5 + (self.W2 / 2) + (self.W1 / 2)
        Z_5 = Z5 + (self.W2 / 2) - (self.W1 / 2)
        # We go thought the zone by Rad then Tan, starting by (0,0)
        surf_list = list()
        for jj in range(Ntan):  # jj from 0 to Ntan-1
            for ii in range(Nrad):  # ii from 0 to Nrad-1
                Z1 = Z[ii][jj]
                Z2 = Z[ii][jj + 1]
                Z3 = Z[ii + 1][jj + 1]
                Z4 = Z[ii + 1][jj]
                point_ref = (Z1 + Z2 + Z3 + Z4) / 4
                # With one zone the order would be [Z7,Z4,Z5,Z6]
                curve_list = list()
                curve_list.append(Segment(Z1, Z2))
                curve_list.append(
                    Segment(
                        Z2,
                        Z3,
                        prop_dict={DRAW_PROP_LAB: False},
                    )
                )
                curve_list.append(
                    Segment(
                        Z3,
                        Z4,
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
        if (
            Ntan == 2
            and Nrad == 1
            and (
                (self.W1 != self.W2 and self.H1 != 0)
                or (self.H1 == 0 and self.W0 != self.W2)
            )
        ):
            if self.H1 > 0:  # Cut on W1
                ZOm = point_dict["Z4"]
                ZOp = point_dict["Z9"]
            else:  # Cut on W0
                ZOm = point_dict["Z2"]
                ZOp = point_dict["Z11"]
            # Cut Ox- surface
            arc_to_cut = surf_list[0].line_list[0]
            arc1, arc2 = arc_to_cut.split_line(Z1=0, Z2=ZOm)
            surf_list[0].line_list = [arc1[0], arc2[0]] + surf_list[0].line_list[1:]
            surf_list[0].line_list[1].prop_dict = {DRAW_PROP_LAB: False}
            # Cut Ox+ surface
            arc_to_cut = surf_list[1].line_list[0]
            arc1, arc2 = arc_to_cut.split_line(Z1=0, Z2=ZOp)
            surf_list[1].line_list = [arc1[0], arc2[0]] + surf_list[1].line_list[1:]
            surf_list[1].line_list[0].prop_dict = {DRAW_PROP_LAB: False}

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)
        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW29 import *


    def check(self):
        """Check that the SlotW29 object is correct

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        None

        Raises
        -------
        S29_W01CheckError
            You must have W0 <= W1

        S29_W12CheckError
            You must have W1 <= W2

        S29_H2CheckError
            You must have H2 > 0

        """
        if self.W1 < self.W0:
            raise S29_W01CheckError("You must have W0 <= W1")

        elif self.H2 == 0:
            raise S29_H2CheckError("You must have H2 > 0")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo()

        # Computation of the arc height
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        if self.is_outwards():
            return abs(Rbo - Harc + self.H0 + self.H1 + self.H2 + 1j * self.W2 / 2.0) - Rbo
        else:
            return self.H0 + self.H1 + self.H2 + Harc
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
