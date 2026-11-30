    # -*- coding: utf-8 -*-
    from ....Methods.Slot.VentilationTrap import *


    def check(self):
        """Make sure that the ventialtion parameters are correctly set

        Parameters
        ----------
        self : VentilationTrap
            A VentilationTrap object
        """

        if not isinstance(self.Zh, int):
            raise VentilationTrapInstanceError("Zh must be a integer")
        if not isinstance(self.H0, float) and not isinstance(self.H0, int):
            raise VentilationTrapInstanceError("H0 must be a float or int")
        if not isinstance(self.D0, float) and not isinstance(self.D0, int):
            raise VentilationTrapInstanceError("D0 must be a float or int")
        if not isinstance(self.Alpha0, float) and not isinstance(self.Alpha0, int):
            raise VentilationTrapInstanceError("Alpha0 must be a float or int")
    # -*- coding: utf-8 -*-

    from numpy import sqrt


    def comp_radius(self):
        """Compute the radius of the two circle that contains all the ventilation
        ducts

        Parameters
        ----------
        self : VentilationTrap
            A VentilationTrap object

        Returns
        -------
        (Rmin, Rmax): tuple
            Tuple of circle radius [m]

        """

        self.check()

        Rmin = sqrt(self.W1**2 + self.H0**2)
        Rmax = sqrt(self.W2**2 + (self.H0 + self.D0) ** 2)

        return (Rmin, Rmax)
