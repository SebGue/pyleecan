    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW16
            A SlotW16 object

        Returns
        -------
        curve_list: llist
            A list of 4 Segment and 5 Arc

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
        ]
        return [line for line in curve_list if line is not None]
    from ....Methods.Slot.SlotW16 import S16OutterError, S16AlphaT
    from numpy import pi, arcsin


    def check(self):
        """Check that the SlotW16 object is correct

        Parameters
        ----------
        self : SlotW16
            A SlotW16 object

        Returns
        -------
        None

        Raises
        -------
        S16OutterError
            Slot 16 must be on internal lamination only
        """
        if self.is_outwards():
            raise S16OutterError("Slot 16 must be on internal lamination only")

        # Check W3 at min radius
        Rbo = self.get_Rbo()
        sp = 2 * pi / self.Zs  # slot pitch
        alphaT = 2 * arcsin(self.W3 * 0.5 / (Rbo - self.H0 - self.H2))

        if alphaT >= sp:
            raise S16AlphaT(
                "Tooth is larger than the slot pitch angle: reduce W3, H2 or Zs"
            )
