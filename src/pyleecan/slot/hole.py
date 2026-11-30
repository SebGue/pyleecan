    from ....Methods.Slot.Hole import MagnetIndexError


    def get_magnet_by_id(self, index):
        """Return the magnet at the corresponding index
        returns None is the magnet is None
        Raise error if the hole doesn't have a magnet for the corresponding index

        Parameters
        ----------
        self : Hole
            A Hole object
        index : int
            Index of the magnet to return
        Returns
        -------
        magnet : Magnet
            Magnet object (or None)
        """

        label = "magnet_" + str(index)
        if hasattr(self, label):
            return getattr(self, label)
        elif hasattr(self, "magnet_dict") and label in self.magnet_dict:
            return self.magnet_dict[label]
        else:
            raise MagnetIndexError(
                "Hole of type " + str(type(self)) + " has no magnet " + label
            )
    def get_magnet_dict(self):
        """Return a dictionary with all the magnets of the Hole

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        magnet_dict : {Magnet}
            Dictionary of magnet (key = magnet_X, value= Magnet or None)
        """

        if hasattr(self, "magnet_dict"):
            return self.magnet_dict
        else:
            ii = 0
            magnet_dict = dict()
            while hasattr(self, "magnet_" + str(ii)):
                magnet_dict["magnet_" + str(ii)] = getattr(self, "magnet_" + str(ii))
                ii += 1
            return magnet_dict
