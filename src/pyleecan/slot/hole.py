    from ....Methods import ParentMissingError


    def get_Rext(self):
        """Return the parent lamination exterior radius

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        Rext: float
            The parent lamination exterior radius [m]

        """

        if self.parent is not None:
            return self.parent.Rext
        else:
            raise ParentMissingError("Error: The hole is not inside a Lamination")
    # -*- coding: utf-8 -*-


    def has_magnet(self):
        """Return if the Hole has magnets

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        has_magnet : bool
            False

        """

        return False
