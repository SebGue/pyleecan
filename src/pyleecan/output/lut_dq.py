    def get_index_open_circuit(self):
        """Get index of open circuit point in output list

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        -------
        index : int
            Index of open circuit point in output list

        """

        # Find Id=Iq=0
        OP_list = self.get_OP_array("Id", "Iq").tolist()
        if [0, 0] in OP_list:
            index = OP_list.index([0, 0])
        else:
            index = None

        return index
    def get_L_dqh(self, Id, Iq, L_endwinding=0, Phi_dqh=None):
        """Get the total dqh inductance
        TODO: calculate end-winding inductance from machine

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        Id : float
            current Id
        Iq : float
            current Iq
        L_endwinding : float
            end winding inductance provided by user
        Phi_dqh: ndarray
            Stator winding dqh flux

        Returns
        ----------
        Ldqh : ndarray
            ddqh inductance
        """

        Lmdqh = self.get_Lm_dqh(Id=Id, Iq=Iq, Phi_dqh=Phi_dqh)

        if Lmdqh is None:
            return None
        else:
            return Lmdqh + L_endwinding
