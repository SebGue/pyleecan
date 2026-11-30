    def __getitem__(self, idx):
        """Method to behave like a dict and iterate in the object"""
        return self.loss_dict.__getitem__(idx)
    def __len__(self):
        """Method to behave like a dict and iterate in the object"""
        return len(self.loss_dict)
    from numpy import pi


    def get_loss_density_ag(self):
        """Get loss density in the airgap

        Parameters
        ----------
        self : OutLoss
            an OutLoss object

        Returns
        -------
        loss_density_ag : float
            airgap loss density [W/m^2]

        """

        loss = self.get_loss_overall()

        machine = self.parent.simu.machine

        Rag = machine.comp_Rgap_mec()
        Sag = 2 * pi * Rag * machine.stator.L1

        loss_density_ag = loss / Sag

        return loss_density_ag
    def get_loss_overall(self):
        """Get overall loss by summing all losses in OutLoss

        Parameters
        ----------
        self : OutLoss
            an OutLoss object

        Returns
        -------
        loss : float
            overall loss [W]

        """

        overall_loss = 0

        for loss in self.loss_dict.values():
            if loss.scalar_value is not None:
                overall_loss += loss.scalar_value

        return overall_loss
