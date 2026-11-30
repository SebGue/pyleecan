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
