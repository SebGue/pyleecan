    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM58 import *


    def check(self):
        """Check that the HoleM58 object is correct

        Parameters
        ----------
        self : HoleM58
            A HoleM58 object

        Returns
        -------
        None

        Raises
        _______
        S58_WCheckError
            You must have W1+W2 <= W0
        """
        # Check that everything is set
        if self.W0 is None:
            raise S58_NoneError("You must set W0 !")
        elif self.W1 is None:
            raise S58_NoneError("You must set W1 !")
        elif self.W2 is None:
            raise S58_NoneError("You must set W2 !")
        elif self.W3 is None:
            raise S58_NoneError("You must set W3 !")
        elif self.R0 is None:
            raise S58_NoneError("You must set R0 !")
        elif self.H0 is None:
            raise S58_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S58_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S58_NoneError("You must set H2 !")

        Rext = self.get_Rext()

        if self.W0 < self.W1 + self.W2:
            raise S58_WCheckError("You must have W1+W2 <= W0")
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM58
            a HoleM58 object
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
        S0 = Segment(point_dict["Z6"], point_dict["Z7"])
        mag_dict["magnet_0"] = S0.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
