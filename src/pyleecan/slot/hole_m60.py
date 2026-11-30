    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM60 import *


    def check(self):
        """Check that the HoleM60 object is correct

        Parameters
        ----------
        self : HoleM60
            A HoleM60 object

        Returns
        -------
        None

        Raises
        _______
        S60_WCheckError
            You must have W1+H0 <= W2
        """
        # Check that everything is set
        if self.W0 is None:
            raise S60_NoneError("You must set W0 !")
        elif self.W1 is None:
            raise S60_NoneError("You must set W1 !")
        elif self.W2 is None:
            raise S60_NoneError("You must set W2 !")
        elif self.W3 is None:
            raise S60_NoneError("You must set W3 !")
        elif self.H0 is None:
            raise S60_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S60_NoneError("You must set H1 !")

        if (self.W1 + self.H0) > self.W2:
            raise S60_WCheckError("You must have (W1 + H0) <= W2")
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM60
            a HoleM60 object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        # Comp magnet
        point_dict = self._comp_point_coordinate()

        mag_dict = dict()
        S0 = Segment(point_dict["ZM4s"], point_dict["ZM3s"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["ZM3"], point_dict["ZM4"])
        mag_dict["magnet_1"] = S1.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
