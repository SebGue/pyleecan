    from ....Methods.Geometry.PolarArc import *


    def check(self):
        """check if the PolarArc object is correct

        Parameters
        ----------
        self : PolarArc
            a PolarArc Object

        Returns
        -------
        None

        Raises
        ------
        AnglePolarArcError
            The angle of a polar arc must be different to 0

        """
        if self.angle == 0:
            raise AnglePolarArcError("The angle of a polar arc must be different to 0")
    # -*-- coding: utf-8 -*
    def comp_length(self):
        """Returns the length of the PolarArc

        Parameters
        ----------
        self : PolarArc
            a PolarArc object


        Returns
        -------
        length : float
            length of the PolarArc [m]
        """
        # check if the PolarArc is correct
        self.check()

        lines = self.get_lines()
        length = 0
        for line in lines:
            length += line.comp_length()
        return length
