    from numpy import sqrt
    from ....Functions.Geometry.circle_from_3_points import circle_from_3_points


    def _comp_R0(self):
        """Compute the radius of the circle

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        R0 : float
            Radius of the circle [m]
        """

        if self.is_H0_bore is None:
            self.is_H0_bore = True  # Set default value

        if self.is_H0_bore:
            return self._comp_point_coordinate()["R0"]
        else:
            # R0 is the radius of the circle
            # Pythagore in Triangle: Center, Z2, middle(Z1,Z2)
            # R0**2 = (W0/2)**2 + (H0-R0)**2

            return ((self.W0 / 2) ** 2 + self.H0**2) / (2 * self.H0)
    from numpy import exp

    from ....Classes.Arc1 import Arc1


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        curve_list: list
            A list of one Arc
        """

        line_dict = self._comp_line_dict()

        curve_list = [
            line_dict["1-M"],
            line_dict["M-2"],
        ]
        return [line for line in curve_list if line is not None]
