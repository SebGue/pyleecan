    def append(self, elem):
        """Method to behave like a list and access quickly to output_list"""
        return self.output_list.append(elem)
    def count(self, x):
        """
        Return the number of times x appears in the list.
        """

        return self.output_list.count(x)
    def get_param_simu(self, idx):
        """
        Return the list of parameter values for a specific simulation
        """
        assert len(idx) == len(self.shape)

        # Create a list to store values
        param_value = []
        for pe in self.paramexplorer_list:
            param_value.append(pe.value[idx])

        return param_value
    from ....Methods.Output.XOutput import XOutputError


    def get_paramexplorer(self, symbol):
        """Get the ParamExplorer with symbol
        Parameters
        ----------
        symbol: str
            ParamExplorer symbol
        """
        for paramexplorer in self.paramexplorer_list:
            if paramexplorer.symbol == symbol:
                return paramexplorer

        raise XOutputError("Unknown symbol {}".format(symbol))
