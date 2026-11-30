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
    import numpy as np

    from ....Classes.MeshSolution import MeshSolution
    from ....Functions.MeshSolution.build_solution_data import build_solution_data


    def get_meshsolution(self):
        """Get loss density meshsolution

        Parameters
        ----------
        self : OutLoss
            an OutLoss object

        Returns
        -------
        ms_loss : MeshSolution
            Losses as function of time on the machine mesh

        """

        if self.meshsolution is None:
            # Get magnetic output
            outmag = self.parent.mag

            # Get mesh and groups from magnetic meshsolution
            meshsol = outmag.meshsolution
            mesh = meshsol.mesh
            group = meshsol.group

            # Get axes
            Ndim1 = list(self.loss_dict.values())[0].loss_density.shape[0]
            Indice_Element = self.axes_dict["indice_element"]
            Nelem = Indice_Element.get_length()
            if list(self.loss_dict.values())[0].loss_density.shape[0] == 1:
                axis_list = [self.axes_dict["freqs"].copy(), Indice_Element.copy()]
            else:
                axis_list = [self.axes_dict["time"].copy(), Indice_Element.copy()]

            # Get loss density values stored in OutLossModelTime objects
            loss_density = np.zeros((Ndim1, Nelem), dtype=float)
            for outloss in self.loss_dict.values():
                Igrp = group[outloss.group]
                loss_density[:, Igrp] += outloss.loss_density

            # Build SolutionData
            solution_data = build_solution_data(
                field=loss_density,
                axis_list=axis_list,
                name="Loss density",
                symbol="L",
                unit="W/m3",
                type_element="triangle",
            )

            # Build meshsolution
            self.meshsolution = MeshSolution(
                solution_dict={solution_data.label: solution_data},
                label=solution_data.label,
                mesh=mesh,
                group=group,
                dimension=2,
            )

        return self.meshsolution
    def get_power_dict(self):
        """Return a dictionnary with all the scalar losses

        Parameters
        ----------
        self : OutLoss
            An OutLoss object

        Returns
        -------
        power_dict : {float}
            Dictionnary of all the scalar losses
        """

        if self.parent is None:
            raise Exception("Error: OutLoss is not in Output object")
        out = self.parent
        if out.elec is None or out.elec.OP is None:
            raise Exception("Error: OP is not set")

        power_dict = dict(
            [
                (o.name, o.get_loss_scalar(out.elec.OP.felec))
                for o in self.loss_dict.values()
            ]
        )

        if out.mag is not None and out.mag.Pem_av is not None:
            power_dict["total_power"] = out.mag.Pem_av

        return power_dict
    from numpy import array, linspace

    from ....Functions.SciDataTool.Plot.plot_2D import plot_2D


    def plot_losses(self, N0_array=None, save_path=None, is_show_fig=True):
        """Plot the losses as a fct of speed

        Parameters
        ----------
        self : OutLoss
            An OutLoss object
        N0_array : ndarray
            speed array to use as X axis [rpm]
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_show_fig : bool
            True to show figure after plot
        """

        if N0_array is None:
            N0_array = linspace(10, 8000, 100)
        if self.parent is None:
            raise Exception("Error: OutLoss is not in Output object")

        p = self.parent.simu.machine.get_pole_pair_number()

        array_list = [
            array([out_loss.get_loss_scalar(speed / 60 * p) for speed in N0_array])
            for out_loss in self.loss_dict.values()
        ]

        plot_2D(
            [N0_array],
            array_list,
            xlabel="Speed [rpm]",
            ylabel="Losses [W]",
            legend_list=[out_loss.name for out_loss in self.loss_dict.values()],
            is_show_fig=is_show_fig,
            save_path=save_path,
        )
