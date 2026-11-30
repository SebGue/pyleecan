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
