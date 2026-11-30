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
    import numpy as np


    def get_Lm_dqh(self, Id, Iq, Phi_dqh=None):
        """Get the magnetizing dqh inductance

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        Id : float
            current Id
        Iq : float
            current Iq
        Phi_dqh: ndarray
            Stator winding dqh flux

        Returns
        ----------
        Lmdqh : ndarray
            magnetizing dqh inductance
        """

        if Phi_dqh is None:
            Phi_dqh = self.interp_Phi_dqh(Id=Id, Iq=Iq)

        # Get dqh flux linkage (without currents, only due to PM)
        Phi_dqh_mag = self.get_Phi_dqh_mag_mean()

        if Phi_dqh_mag is not None:
            # Init dqh current
            if np.isscalar(Id) and np.isscalar(Iq):
                I_dqh = np.zeros(3)
            else:
                I_dqh = np.zeros((3, Id.size))
                Phi_dqh_mag = Phi_dqh_mag[:, None]
            I_dqh[0] = Id
            I_dqh[1] = Iq
            I_dqh[2] = 1

            # Divide flux by current to get inductance
            Lmdqh = (Phi_dqh - Phi_dqh_mag) / I_dqh
        else:
            Lmdqh = None

        return Lmdqh
    from ....Functions.Electrical.dqh_transformation import n2dqh_DataTime


    def get_Phi_dqh_mag(self):
        """Get magnet flux linkage over time in DQH frame

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        ----------
        Phi_dqh_mag : DataND
            magnets flux linkage in dqh frame (Nt_tot, 3)
        """

        if self.Phi_dqh_mag is None:
            # Find Id=Iq=0
            ii = self.get_index_open_circuit()

            if ii is not None:
                stator_label = self.simu.machine.stator.get_label()

                phase_dir = self.output_list[ii].elec.phase_dir

                # Integrate stator winding flux contained in LUT over z
                Phi_wind0 = (
                    self.output_list[ii]
                    .mag.Phi_wind_slice[stator_label]
                    .get_data_along("time", "phase", "z=integrate")
                )

                # dqh transform
                Phi_dqh_mag = n2dqh_DataTime(
                    Phi_wind0,
                    is_dqh_rms=True,
                    phase_dir=phase_dir,
                )

                # Store for next call
                self.Phi_dqh_mag = Phi_dqh_mag

        return self.Phi_dqh_mag
