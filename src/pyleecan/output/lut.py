    def get_eec(self):
        """Get the Electrical Equivalent Circuit

        Parameters
        ----------
        self : LUT
            a LUT object

        Returns
        ----------
        eec : EEC
            Electrical Equivalent Circuit
        """

        if self.simu is None:
            return None
        if self.simu.elec is None:
            return None
        return self.simu.elec.eec
    def get_OP_array(self, *arg_list):
        """Get the Operating Point array

        Parameters
        ----------
        self : LUT
            a LUT object

        Returns
        ----------
        OP_array : ndarray
            Operating Point Matrix object
        """

        OPM = self.get_OP_matrix_obj()
        return OPM.get_OP_array(*arg_list)
    def get_OP_matrix_obj(self):
        """Get the Operating Point Matrix

        Parameters
        ----------
        self : LUT
            a LUT object

        Returns
        ----------
        OP_matrix : OPMatrix
            Operating Point Matrix object
        """

        if self.simu is None:
            return None
        var_load = self.simu.get_var_load()
        if var_load is None:
            return None
        return var_load.OP_matrix
    def get_phase_dir(self):
        """Return the Rotation direction of the stator phases

        Parameters
        ----------
        self : LUT
            A LUT object

        Returns
        -------
        phase_dir : int
            Rotation direction of the stator phase
        """

        return self.output_list[0].elec.phase_dir
