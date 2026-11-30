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
    from numpy import sqrt


    def comp_nb_radial_wire(self):
        """Return number of adjacent wires in radial direction

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Nwppc_rad: int
            Number of adjacent wires in radial direction

        """

        return int(sqrt(self.Nwppc))
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface(self):
        """Compute the surface of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        S: float
            Surface of the conductor (with insulation) [m**2]

        """

        return pi * ((self.comp_width() / 2.0) ** 2)
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface_active(self):
        """Compute the active surface of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        Sact = ((self.Wwire / 2.0) ** 2) * pi * self.Nwppc

        return Sact
    # -*- coding: utf-8 -*-


    def comp_width(self):
        """Compute the width of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        W: float
            Width of the conductor [m]

        """

        if self.Wins_cond is None:
            if self.Nwppc == 1:
                Wins_wire = self.Wins_wire if self.Wins_wire is not None else 0
                width = self.Wwire + 2 * Wins_wire
            else:
                raise Exception("Conductor diameter not set")
        else:
            width = self.Wins_cond

        return width
