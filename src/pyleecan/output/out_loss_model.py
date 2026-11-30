    def get_loss_scalar(self, felec=None):
        """Get loss power from coefficients stored in coeff_dict

        Parameters
        ----------
        self : OutLossModel
            an OutLossModel object
        felec : float
            the electrical frequency [Hz]

        Returns
        -------
        Ploss : float
            loss power for the specified frequency [W]
        """

        if self.coeff_dict is None:
            return self.scalar_value  # Can be None
        else:
            if felec is None:
                output = self.parent.parent
                felec = output.elec.OP.felec
            Ploss = 0
            for key, value in self.coeff_dict.items():
                Ploss += value * felec ** float(key)
            self.scalar_value = Ploss
        return self.scalar_value
    from ....Classes.DataFreq import DataFreq

    from ....Classes.MeshSolution import MeshSolution
    from ....Classes.SolutionData import SolutionData


    def get_mesh_solution(self):
        """Returns the MeshSolution object corresponding to the losses

        Parameters
        ----------
        self : OutLossModel
            Result of a Loss model computation

        Returns
        -------
        MS : MeshSolution
            Losses as fct(freq) on the machine mesh
        """
        output = self.parent.parent
        # group = meshsol.group
        axes_dict = self.parent.axes_dict
        # freqs = axes_dict["freqs"].get_values()
        # Nelem = meshsol.mesh.element["triangle"].nb_element

        # If = np.argmin(np.abs(freqs[:, None] - self.freqs[None, :]), axis=0)[:, None]
        # Ie = np.array(group[self.group])[None, :]
        # global_loss_density = np.zeros((freqs.size, Nelem))
        # global_loss_density[If, Ie] += self.loss_density

        # TODO : Do time dependent version
        # output = self.parent.parent
        # axes_dict = self.parent.axes_dict

        # Igrp = output.mag.meshsolution.group[self.name]

        # Indice = Data1D(
        #     name="indice",
        #     values=Igrp,
        #     is_components=True,
        #     is_overlay=False,
        # )

        # Loss_density_df = DataTime(
        #     name=f"{self.name} loss density",
        #     unit="W/m3",
        #     symbol="L",
        #     values=self.loss_density,
        #     is_real=True,
        #     axes=[axes_dict["time"], Indice],
        # )

        # Loss_density_sd = SolutionData(
        #     label=Loss_density_df.name,
        #     field=Loss_density_df,
        #     unit=Loss_density_df.unit,
        # )

        # ms_loss = MeshSolution(
        #     label=Loss_density_sd.label,
        #     group=ms_mag.group,
        #     mesh=ms_mag.mesh,
        #     solution_dict={Loss_density_sd.label: Loss_density_sd},
        #     dimension=2,
        # )

        ms_mag = output.mag.get_meshsolution()

        Loss_density_df = DataFreq(
            name=f"{self.name} loss density",
            unit="W/m3",
            symbol="L",
            values=self.loss_density,
            is_real=True,
            axes=[axes_dict["freqs"], axes_dict["indice"]],
        )

        Loss_density_sd = SolutionData(
            label=Loss_density_df.name,
            field=Loss_density_df,
            unit=Loss_density_df.unit,
        )

        ms_loss = MeshSolution(
            label=Loss_density_sd.label,
            group=ms_mag.group,
            mesh=ms_mag.mesh,
            solution_dict={Loss_density_sd.label: Loss_density_sd},
            dimension=2,
        )

        return ms_loss
    def plot_mesh(self, group_names=None, save_path=None):
        """Plot the losses on the mesh solution

        Parameters
        ----------
        self : OutLossModel
            An OutLossModel object
        group_names : list
            a list of str corresponding to group name(s)
        save_path : str
            path to save the figure

        """
        return (
            self.get_mesh_solution()
            .get_group(group_names)
            .plot_contour(
                "freqs=sum",
                label=f"{self.name} loss density",
                save_path=save_path,
            )
        )

        # TODO : do time-dependent version
        # return (
        #     self.get_mesh_solution()
        #     .get_group(group_names)
        #     .plot_contour(
        #         "time[0]",
        #         label=f"{self.name} loss density",
        #         save_path=save_path,
        #     )
        # )
