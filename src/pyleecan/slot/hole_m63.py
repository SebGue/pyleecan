    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM63 import *
    from numpy import sqrt


    def check(self):
        """Check that the HoleM63 object is correct

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        None

        Raises
        _______
        S63_WCheckError
        """

        # Check that everything is set
        if self.W0 is None:
            raise S63_NoneError("You must set W0 !")
        elif self.H0 is None:
            raise S63_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S63_NoneError("You must set H1 !")
    from numpy import pi
    from ....Classes.Segment import Segment
    from pyleecan.Classes.Arc1 import Arc1
    from pyleecan.Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM63
            a HoleM63 object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        # Comp magnet
        point_dict = self._comp_point_coordinate()
        Rbo = self.get_Rbo()

        mag_dict = dict()
        S0 = Segment(begin=point_dict["Z4"], end=point_dict["Z1"])
        mag_dict["magnet_0"] = S0.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
