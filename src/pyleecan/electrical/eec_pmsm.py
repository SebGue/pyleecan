    def comp_joule_losses(self, out_dict, machine):
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            a Machine object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        qs = machine.stator.winding.qs
        Id, Iq = out_dict["Id"], out_dict["Iq"]
        R1 = self.R1

        # Id and Iq are in RMS
        Pj_losses = qs * R1 * (Id**2 + Iq**2)

        out_dict["Pj_losses"] = Pj_losses

        return out_dict
    def comp_Ld(self):
        """Compute and set the stator winding inductance along d-axis for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        """

        Id = self.OP.get_Id_Iq()["Id"]
        if Id not in [None, 0]:
            if self.Phid is None:
                self.comp_Phidq()
            if self.Phid_mag is None:
                self.comp_Phidq_mag()
            self.Ld = (self.Phid - self.Phid_mag) / Id
        else:
            self.Ld = None
