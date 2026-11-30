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
