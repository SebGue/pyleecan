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

        return len(self.value)
    def get_value(self):
        """Return parameters values"""
        return self.value
