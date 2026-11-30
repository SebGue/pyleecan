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
