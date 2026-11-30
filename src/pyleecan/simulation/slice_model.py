    from numpy import array, unique

    from ....Classes.DataPattern import DataPattern
    from ....Classes.Norm_ref import Norm_ref


    def get_data(self):
        """Return the slice data object

        Parameters
        ----------
        self : SliceModel
            a SliceModel object

        Returns
        -------
        Slice: DataPattern
            Slice axis

        """

        # Get all z values
        values_whole = array(self.z_list)

        # Keep only unique values of relative skew between stator and rotor
        (_, unique_indices, rebuild_indices) = unique(
            (self.angle_stator - self.angle_rotor).round(decimals=4),
            return_index=True,
            return_inverse=True,
        )
        values = values_whole[unique_indices]
        unique_indices = unique_indices.tolist()
        rebuild_indices = rebuild_indices.tolist()

        # Setup other parameters
        normalizations = {"x L": Norm_ref(ref=self.L)}
        is_step = self.is_step

        # Create DataPattern
        Slice = DataPattern(
            name="z",
            unit="m",
            values=values,
            rebuild_indices=rebuild_indices,
            unique_indices=unique_indices,
            values_whole=values_whole,
            is_step=is_step,
            normalizations=normalizations,
        )

        return Slice
    from ....Methods.Simulation.Input import InputError
    from numpy import linspace, sqrt, pi
    from scipy.stats import norm


    def get_distribution(self):
        """Returns the slice distribution

        Parameters
        ----------
        self : SliceModel
            a SliceModel object

        Returns
        -------
        z_list : list
            list of slice positions (to be multiplied by lamination length)
        """

        if self.Nslices == 1:
            z_list = [0]

        else:
            type_distribution = self.type_distribution

            if type_distribution not in ["uniform", "gauss", "user-defined"]:
                raise InputError(
                    "Unknow skew slice distribution: "
                    + type_distribution
                    + ". Choose from "
                    "uniform"
                    ", "
                    "gauss"
                    " or "
                    "user-defined"
                    ""
                )

            if type_distribution == "uniform":
                z_list = linspace(-0.5, 0.5, self.Nslices).tolist()

            elif type_distribution == "gauss":
                Npoints = self.Nslices
                if Npoints % 2 == 0:
                    x = linspace(-1, 0, int(Npoints))
                    dist = norm.pdf(x, 0, 1)
                    # Rescale so that max = 0.5
                    dist = dist / (1 / sqrt(2 * pi) - dist[0]) * 0.5
                    dist_list = (dist - dist[-1]).tolist()
                    z_list = [z for (i, z) in enumerate(dist_list) if i % 2 == 0]
                    z_list = z_list + [-z for z in reversed(z_list)]
                else:
                    x = linspace(-1, 0, int((Npoints + 1) / 2))
                    dist = norm.pdf(x, 0, 1)
                    # Rescale so that max = 0.5
                    dist = dist / (1 / sqrt(2 * pi) - dist[0]) * 0.5
                    z_list = (dist - dist[-1]).tolist()
                    z_list = z_list[:-1] + [-z for z in reversed(z_list)]

            elif type_distribution == "user-defined":
                if self.z_list is None:
                    raise InputError(
                        "Missing z_list for skew user-defined slice distribution"
                    )
                for z in self.z_list:
                    if z < -0.5 or z > 0.5:
                        raise InputError(
                            "In skew model with user-defined distribution: z_list should be distributed between -0.5 and 0.5"
                        )
                z_list = self.z_list

        return z_list
    from numpy import pi

    from ....Functions.Plot import dict_2D
    from ....Functions.SciDataTool.Plot.plot_2D import plot_2D


    def plot(
        self,
        skew_axis=None,
        fig=None,
        ax=None,
        lam_name="",
        is_show_fig=False,
        save_path=None,
        win_title=None,
    ):
        """Plots skew angle

        Parameters
        ----------
        self : Skew
            a Skew object

        """

        angle_list, z_list = self.comp_pattern()

        plot_2D(
            [z_list],
            [[a * 180 / pi for a in angle_list]],
            xlabel="Axial direction [m]",
            ylabel=lam_name + " skew angle [°]",
            type_plot="curve_point",
            fig=fig,
            ax=ax,
            is_show_fig=is_show_fig,
            save_path=save_path,
            win_title=win_title,
            **dict_2D,
        )
