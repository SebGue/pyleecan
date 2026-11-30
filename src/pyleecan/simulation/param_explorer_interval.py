    def get_max(self):
        """Return the maximum value of the ParamExplorer

        Parameters
        ----------
        self : ParamExplorerInterval
            A ParamExplorerInterval object

        Returns
        -------
        max_value: float
            Maximum value of the ParamExplorer
        """

        if self.type_value == 0:  # float
            return self.max_value
        else:
            return int(self.max_value)
    def get_min(self):
        """Return the minimum value of the ParamExplorer

        Parameters
        ----------
        self : ParamExplorerInterval
            A ParamExplorerInterval object

        Returns
        -------
        min_value: float
            Minimum value of the ParamExplorer
        """

        if self.type_value == 0:  # float
            return self.min_value
        else:
            return int(self.min_value)
    def get_N(self):
        """Return the number of value of the ParamExplorer

        Parameters
        ----------
        self : ParamExplorerInterval
            A ParamExplorerInterval object

        Returns
        -------
        N: int
            number of value of the ParamExplorer
        """

        return self.N
    from numpy import linspace


    def get_value(self):
        """Return parameters values"""
        assert self.min_value < self.max_value

        if self.type_value_gen == 0:  # linspace
            if self.type_value == 0:
                dtype = float
            elif self.type_value == 1:
                dtype = int
            value = linspace(
                start=self.min_value,
                stop=self.max_value,
                num=self.N,
                endpoint=True,
                dtype=dtype,
            )
            value.tolist()
        return value
