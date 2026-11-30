    from ....Methods.Geometry.Trapeze import *


    def check(self):
        """Check if the Trapeze object is correct

        Parameters
        ----------
        self : Trapeze
            a Trapeze Object


        Returns
        -------
        None

        Raises
        ------
        TrapezeError
            the W1 base of Trapeze must be greater than 0
        TrapezeError
            the W2 base of Trapeze must be greater than 0

        """
        if self.W1 <= 0:
            raise TrapezeError("the W1 base of Trapeze must be greater than 0")

        if self.W2 <= 0:
            raise TrapezeError("the W2 base of Trapeze must be greater than 0")
    # -*-- coding: utf-8 -*
    def comp_length(self):
        """Returns the length of the Trapeze

        Parameters
        ----------
        self : Trapeze
            a Trapeze object


        Returns
        -------
        length: float
            Length of the surface [m]

        """
        # check if the Trapeze is correct
        self.check()
        lines = self.get_lines()
        length = 0
        for line in lines:
            length += line.comp_length()
        return length
    def comp_point_ref(self, is_set=False):
        """Compute the point ref of the Surface

        Parameters
        ----------
        self : Trapeze
            A Trapeze object
        is_set: bool
            True to update the point_ref property

        Returns
        -------
        point_ref : complex
            the reference point of the surface
        """

        point_ref = self.point_ref
        if is_set:
            self.point_ref = point_ref
        return point_ref
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the Trapeze surface

        Parameters
        ----------
        self : Trapeze
            A Trapeze object

        Returns
        -------
        surf: float
            The Trapeze surface [m**2]

        """

        return self.height * (self.W2 + self.W1) / 2
