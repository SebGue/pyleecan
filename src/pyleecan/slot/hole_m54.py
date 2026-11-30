    from numpy import pi, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rext = self.get_Rext()

        # Compute point coordinates
        Zc0 = Rext - self.H0 + self.R1
        Z0 = Rext - self.H0
        Z1 = (self.R1 * exp(1j * (-pi + self.W0 / 2))) + Zc0
        Z2 = (self.R1 * exp(1j * (pi - self.W0 / 2))) + Zc0
        Z4 = ((self.R1 + self.H1) * exp(1j * (-pi + self.W0 / 2))) + Zc0
        Z3 = ((self.R1 + self.H1) * exp(1j * (pi - self.W0 / 2))) + Zc0

        point_dict = dict()
        point_dict["Z0"] = Z0
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Zc0"] = Zc0

        return point_dict
    from numpy import pi, exp

    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Arc) needed to plot the Hole.
        The ending point of a curve is the starting point of the next curve in the
        list

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
        is_simplified : bool
           True to avoid line superposition

        Returns
        -------
        surf_list : list
            List of Air Surface on the slot

        """

        # Get correct label for surfaces
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        vent_label = lam_label + "_" + surf_type + "_R" + str(R_id) + "-"

        Rext = self.get_Rext()
        # Get all the points
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        surf_list = list()
        curve_list = list()
        curve_list.append(Arc1(begin=Z1, end=Z2, radius=-self.R1, is_trigo_direction=False))
        curve_list.append(Arc3(begin=Z2, end=Z3, is_trigo_direction=True))
        curve_list.append(Arc1(begin=Z3, end=Z4, radius=self.R1 + self.H1))
        curve_list.append(Arc3(begin=Z4, end=Z1, is_trigo_direction=True))

        Zref = Rext - self.H0 - self.H1 / 2
        surf_list.append(
            SurfLine(line_list=curve_list, label=vent_label + "T0-S0", point_ref=Zref)
        )

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM54 import *


    def check(self):
        """Check that the HoleM54 object is correct

        Parameters
        ----------
        self : HoleM54
            A HoleM54 object

        Returns
        -------
        None

        Raises
        -------
        H54_W0CheckError
            You must have W0 < 2*pi/Zh
        H54_R1CheckError
            You must have H0 < R1
        """

        # Check that everything is set
        if self.W0 is None:
            raise S54_NoneError("You must set W0 !")
        elif self.R1 is None:
            raise S54_NoneError("You must set R1 !")
        elif self.H0 is None:
            raise S54_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S54_NoneError("You must set H1 !")

        if 2 * pi / self.Zh <= self.W0:
            raise H54_W0CheckError("You must have W0 < 2*pi/Zh")

        if self.R1 <= self.H0:
            raise H54_R1CheckError("You must have H0 < R1")
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM54
            a HoleM54 object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        mag_dict = dict()

        return mag_dict
