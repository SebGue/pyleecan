    import numpy as np

    from ....Classes.OutLossModel import OutLossModel


    def comp_all_losses(
        self,
        axes_dict=None,
        meshsol=None,
    ):
        """Compute all the losses models set in model_dict

        Parameters
        ----------
        self : Loss
            A Loss object
        axes_dict : dict
            Dict containing axes for loss calculation
        meshsol : MeshSolution
            magnetic meshsolution with stator and rotor solutions merged (default: OutMag.get_meshsolution())
        """

        output = self.parent.parent
        out_loss = output.loss
        # Store dict of axes
        if axes_dict is not None:
            out_loss.axes_dict = axes_dict

        if meshsol is None:
            meshsol = output.mag.get_meshsolution()
        group = meshsol.group
        freqs = axes_dict["freqs"].get_values()
        Nelem = meshsol.mesh.element_dict["triangle"].nb_element

        out_loss.loss_dict = dict()
        for key, model in self.model_dict.items():
            # Compute losses for each model
            P_density, f_array = model.comp_loss(meshsol=meshsol)
            if self.is_get_meshsolution:
                loss_density = np.zeros((freqs.size, Nelem))
                If = np.argmin(np.abs(freqs[:, None] - f_array[None, :]), axis=0)[:, None]
                Ie = np.array(group[model.group])[None, :]
                loss_density[If, Ie] += P_density
            else:
                loss_density = None
            # Store results of each model in a different object
            out_loss_model = OutLossModel(
                name=key,
                loss_density=loss_density,
                scalar_value=None,
                coeff_dict=model.coeff_dict,
                group=model.group,
                loss_model=type(model).__name__,
            )
            out_loss.loss_dict[key] = out_loss_model
    from numpy import concatenate, unique

    from ....Classes.Data1D import Data1D


    def comp_axes(self, output, meshsol=None):
        """Compute the axes required in Loss module

        Parameters
        ----------
        self : Loss
            a Loss object
        output : Output
            an Output object (to update)
        meshsol : MeshSolution
            magnetic meshsolution with stator and rotor solutions merged (default: OutMag.get_meshsolution())

        Returns
        -------
        axes_dict: {Data}
            Dict containing Time and Angle axes including (anti-)periodicties used in any Force module
        """

        if meshsol is None:
            meshsol = output.mag.get_meshsolution()

        axes_list = meshsol.get_solution().field.get_axes()
        Time = axes_list[0]

        freqs = Time.get_values(is_oneperiod=True, operation="time_to_freqs")

        if "antiperiod" in Time.symmetries:
            Time_per = Time.copy()
            Time_per.symmetries = {"period": Time.symmetries["antiperiod"]}
            freqs_per = Time_per.get_values(is_oneperiod=True, operation="time_to_freqs")
            freqs = unique(concatenate((freqs, freqs_per)))

        Freqs = Data1D(
            name="freqs", unit="Hz", values=freqs, normalizations=Time.normalizations.copy()
        )

        axes_dict = {"freqs": Freqs, "indice": axes_list[1]}

        return axes_dict
    from ....Methods.Simulation.Input import InputError


    def run(self):
        """Run the Loss module

        Parameters
        ----------
        self : Loss
            A Loss model
        """
        if self.parent is None:
            raise InputError("The Loss object must be in a Simulation object to run")
        if self.parent.parent is None:
            raise InputError("The Loss object must be in an Output object to run")

        self.get_logger().info("Running Loss module")

        # get output
        output = self.parent.parent

        # Merge stator and rotor frame magnetic solutions once for all loss models
        meshsol = output.mag.get_meshsolution()

        axes_dict = self.comp_axes(output, meshsol=meshsol)
        # Comp and store in output
        self.comp_all_losses(axes_dict, meshsol=meshsol)
