    def clear_parameters(self):
        """Clear all the parameters of an EEC_SCIM

        Parameters
        ----------
        self : EEC_SCIM
            An EEC_SCIM object
        """

        self.R1 = None
        self.R2 = None
        self.L1 = None
        self.L2 = None
        self.K21Z = None
        self.K21I = None
        self.Lm_table = None
        self.Im_table = None
        self.Xkr_skinS, self.Xke_skinS = 1, 1
        self.Xkr_skinR, self.Xke_skinR = 1, 1
    def comp_joule_losses(self, out_dict, machine):
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            a Machine object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        # TODO utilize loss models instead here
        # compute stator joule losses
        qs = machine.stator.winding.qs

        P_joule_s = qs * self.R1 * abs(self.I1) ** 2
        P_joule_r = qs * self.R2 * abs(self.I2) ** 2

        out_dict["Pj_losses"] = P_joule_s + P_joule_r

        return out_dict
