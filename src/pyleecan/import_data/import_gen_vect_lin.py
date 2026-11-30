    from ....Methods.Import import ImportError


    def check(self):
        """Check that the object is correctly set"""
        if self.start is None:
            raise ImportError("Start must not be None")
        if self.stop is None:
            raise ImportError("Stop must not be None")
        if self.num is None:
            raise ImportError("Num must not be None")
        if self.stop <= self.start:
            raise ImportError("You must have start < stop")
        if self.endpoint is None:
            self.endpoint = True
    def comp_step(self):
        """Compute the Step between two points of the linspace"""

        self.check()
        data = self.get_data()
        return data[1] - data[0]
    # -*- coding: utf-8 -*-

    from numpy import linspace


    def get_data(self):
        """Generate the linspace vector

        Parameters
        ----------
        self : ImportGenVectLin
            An ImportGenVectLin object

        Returns
        -------
        vect: ndarray
            The generated linspace vector

        """

        vect = linspace(
            start=self.start, stop=self.stop, num=int(self.num), endpoint=self.endpoint
        )

        return self.edit_matrix(vect)
