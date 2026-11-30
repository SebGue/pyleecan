    def __delitem__(self, key):
        """Called to implement deletion of self[key]."""
        return self.xoutput_dict.__delitem__(key)
    def __getitem__(self, idx):
        """Method to behave like a list or a dict and iterate in the object"""
        if isinstance(idx, int) or isinstance(idx, slice):
            return self.output_list.__getitem__(idx)
        else:
            return self.xoutput_dict.__getitem__(idx)
    def __iter__(self):
        """Method to behave like a list and iterate in the object"""
        return iter(self.output_list)
    def __len__(self):
        """Method to behave like a list and iterate in the object"""
        if self.nb_simu != None:
            return self.nb_simu
        else:
            return len(self.output_list)
    def __missing__(self, key):
        """
        Called by XOutput.__getitem__() to implement self[key]
        for dict subclasses when key is not in the dictionary.
        """
        return self.xoutput_dict.__missing__(key)
    def __next__(self):
        """Method to behave like a list and iterate in the object"""
        return next(self.output_list)
    def __reversed__(self):
        """Built-in to implement reverse iteration"""
        return reversed(self.output_list)
    def __setitem__(self, key, value):
        """Called to implement assignment to self[key]."""
        if isinstance(key, int) or isinstance(key, slice):
            return self.output_list.__setitem__(key, value)
        else:
            return self.xoutput_dict.__setitem__(key, value)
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
    import numpy as np
    import matplotlib.pyplot as plt
    from ....Classes.OptiObjective import OptiObjective


    def get_pareto_index(self):
        """Return index of individuals in the pareto

        Parameters
        ----------
        self: XOutput

        Returns
        -------
        idx_non_dom: list
            list of index of non dominated individuals
        """

        # Gather fitness results
        data = [
            val.result
            for _, val in self.xoutput_dict.items()
            if isinstance(val, OptiObjective)
        ]
        fitness = np.array(data).T

        # Get fitness values and ngen
        is_valid = np.array(self["is_valid"])

        # Keep only valid values
        indx = np.where(is_valid)
        fitness = fitness[indx]

        # Get pareto front
        pareto = fitness

        # Get dominated values
        idx_non_dom = list(range(len(pareto)))
        N = len(pareto)
        for i in range(N):
            for j in idx_non_dom:
                if all(pareto[j] <= pareto[i]) and any(pareto[j] < pareto[i]):
                    idx_non_dom.remove(i)
                    break

        return idx_non_dom
    def get_simu(self, index):
        """
        Generate a simulation according to index

        Parameters
        ----------
        index: int
            simulation index

        Returns
        -------
        simu : Simulation
            simulation generated
        """

        # Get reference simulation
        ref_simu = self.simu

        # Construct the simulation
        simu = ref_simu.copy()
        simu.var_simu = None

        # Run setters
        for paramexplorer in self.paramexplorer_list:
            paramexplorer.setter(simu, paramexplorer.value[index])

        return simu
    def get_symbol_list(self):
        """
        Return the list of the symobl of the DataKeeper and ParamExplorer
        """
        symbol_list = list(self.keys())  # DataKeeper or OptiObjective
        symbol_list.extend([pe.symbol for pe in self.paramexplorer_list])

        return symbol_list
    def get_xoutput_ref(self):
        """Return the reference XOutput (or Output) either from xoutput_ref or output_list

        Parameters
        ----------
        self : XOutput
            A XOutput object
        Returns
        -------
        xoutput_ref: XOutput
            reference XOutput (or Output) (if defined)
        """

        if self.xoutput_ref_index is not None:
            return self.output_list[self.xoutput_ref_index]
        else:
            return self.xoutput_ref
