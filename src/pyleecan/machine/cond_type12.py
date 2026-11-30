    # -*- coding: utf-8 -*-

    from numpy import pi, power

    from ....Methods.Machine.CondType12 import *


    def check(self):
        """Check that the Conductor object is correct

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        None

        Raises
        _______
        C12_WireDontFit
            The wire is too big to fit in the conductor
        C12_WireDontFit
            The wires are too big to fit in the conductor
        """

        Swire = power((self.Wwire + 2 * self.Wins_wire) / 2.0, 2) * pi * self.Nwppc
        Scond = self.comp_surface()

        if Swire > Scond:
            if self.Nwppc == 1:
                raise C12_WireDontFit("The wire is too big to fit in the conductor")
            else:
                raise C12_WireDontFit("The wires are too big to fit in the conductor")
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        H: float
            Height of the conductor [m]

        """

        return self.comp_width()
    def comp_height_wire(self):
        """Return wire diameter

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        W: float
            Wire diameter [m]

        """

        return self.Wwire
    from numpy import sqrt


    def comp_nb_circumferential_wire(self):
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in circumferential direction

        """

        return int(sqrt(self.Nwppc))
