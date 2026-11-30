    from ....Classes.Arc2 import Arc2
    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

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
        Zc = 0

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None

        if self.W2 != self.W0:
            line_dict["2-3"] = Arc2(Z2, Zc, -(self.W2 - self.W0) / 2)
        else:
            line_dict["2-3"] = None
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Arc2(Z4, Zc, self.W2)
        line_dict["5-6"] = Segment(Z5, Z6)
        if self.W2 != self.W0:
            line_dict["6-7"] = Arc2(Z6, Zc, -(self.W2 - self.W0) / 2)
        else:
            line_dict["6-7"] = None

        if self.H0 > 0:
            line_dict["7-8"] = Segment(Z7, Z8)
        else:
            line_dict["7-8"] = None

        # Closing Arc (Rbo)
        line_dict["8-1"] = Arc1(Z8, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["2-7"] = Arc1(
            begin=Z2,
            end=Z7,
            radius=abs(Z7),
            is_trigo_direction=True,
        )
        line_dict["7-2"] = Arc1(
            begin=Z7,
            end=Z2,
            radius=-abs(Z7),
            is_trigo_direction=False,
        )

        return line_dict
    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # comp point coordinate (in complex)
        Z1 = Rbo * exp(-1j * self.W0 / 2)
        if self.is_outwards():
            R1 = Rbo + self.H0
            R2 = Rbo + self.H0 + self.H2
        else:  # inward slot
            R1 = Rbo - self.H0
            R2 = Rbo - self.H0 - self.H2
        Z2 = R1 * exp(-1j * self.W0 / 2.0)
        Z3 = R1 * exp(-1j * self.W2 / 2.0)
        Z4 = R2 * exp(-1j * self.W2 / 2.0)

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import exp

    from ....Classes.Arc2 import Arc2
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Segment) needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        curve_list: llist
            A list of 5 Segment and 3 Arc2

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
    # -*- coding: utf-8 -*-

    from numpy import exp, linspace, meshgrid

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import WIND_LAB, DRAW_PROP_LAB


    def build_geometry_active(self, Nrad, Ntan, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object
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
        surf_list:
            List of surface delimiting the winding zone

        """

        # get the name of the lamination
        lam_label = self.parent.get_label()

        Rbo = self.get_Rbo()

        # Polar Meshgrid
        if self.is_outwards():
            r = linspace(Rbo + self.H0, Rbo + self.H0 + self.H2, Nrad + 1)
        else:
            r = linspace(Rbo - self.H0, Rbo - self.H0 - self.H2, Nrad + 1)

        theta = linspace(-self.W2 / 2.0, self.W2 / 2.0, Ntan + 1)
        Z = meshgrid(r, theta)

        Z = Z[0] * exp(1j * Z[1])
        Z = Z.T
        # if self.is_outwards():
        #     assert Z[0][0] == (Rbo + self.H0) * exp(-1j * self.W2 * 0.5)  # Z6
        #     assert Z[Nrad][0] == (Rbo + self.H0 + self.H2) * exp(-1j * self.W2 * 0.5)  # Z5
        #     assert Z[0][Ntan] == (Rbo + self.H0) * exp(1j * self.W2 * 0.5)  # Z3
        #     assert Z[Nrad][Ntan] == (Rbo + self.H0 + self.H2) * exp(
        #         1j * self.W2 * 0.5
        #     )  # Z4
        # else:
        #     assert Z[0][0] == (Rbo - self.H0) * exp(-1j * self.W2 * 0.5)  # Z6
        #     assert Z[Nrad][0] == (Rbo - self.H0 - self.H2) * exp(-1j * self.W2 * 0.5)  # Z5
        #     assert Z[0][Ntan] == (Rbo - self.H0) * exp(1j * self.W2 * 0.5)  # Z3
        #     assert Z[Nrad][Ntan] == (Rbo - self.H0 - self.H2) * exp(
        #         1j * self.W2 * 0.5
        #     )  # Z4

        surf_list = list()
        for jj in range(Ntan):  # jj from 0 to Ntan-1
            for ii in range(Nrad):  # ii from 0 to Nrad-1
                Z1 = Z[ii][jj]
                Z2 = Z[ii][jj + 1]
                Z3 = Z[ii + 1][jj + 1]
                Z4 = Z[ii + 1][jj]
                point_ref = (
                    Z[ii][jj] + Z[ii][jj + 1] + Z[ii + 1][jj + 1] + Z[ii + 1][jj]
                ) / 4  # the reference point of the surface
                curve_list = list()
                curve_list.append(
                    Arc1(
                        Z1,
                        Z2,
                        abs(Z1),
                        is_trigo_direction=True,
                    )
                )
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
        if (Ntan == 2 and Nrad == 1) and self.W0 != self.W2:
            # Cut Ox- surface
            arc_to_cut = surf_list[0].line_list[0]
            arc1, arc2 = arc_to_cut.split_line(Z1=0, Z2=Rbo * exp(-1j * self.W0 / 2))
            surf_list[0].line_list = [arc1[0], arc2[0]] + surf_list[0].line_list[1:]
            surf_list[0].line_list[1].prop_dict = {DRAW_PROP_LAB: False}
            # Cut Ox+ surface
            arc_to_cut = surf_list[1].line_list[0]
            arc1, arc2 = arc_to_cut.split_line(Z1=0, Z2=Rbo * exp(1j * self.W0 / 2))
            surf_list[1].line_list = [arc1[0], arc2[0]] + surf_list[1].line_list[1:]
            surf_list[1].line_list[0].prop_dict = {DRAW_PROP_LAB: False}

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)
        return surf_list
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW22 import *


    def check(self):
        """Check that the SlotW22 object is correct

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        None

        Raises
        -------
        S22_A02CheckError
            You must have W0 <= W2
        S22_SpCheckError
            You must have W2 < 2*pi/Zs
        """
        if self.W2 < self.W0:
            raise S22_A02CheckError("You must have W0 <= W2")

        if 2 * pi / self.Zs <= self.W2:
            raise S22_SpCheckError("You must have W2 < 2*pi/Zs")
    # -*- coding: utf-8 -*-


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return self.W0
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H0 + self.H2
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
