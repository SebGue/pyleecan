    from ....Classes._swat_em import datamodel
    from ....definitions import config_dict
    from ....Functions._swat_em import plots
    from ....Functions._swat_em.config import config


    def plot_radial(self, is_show_fig=True):
        """Plots the winding radial pattern

        Parameters
        ----------
        self : Winding
            A Winding object
        is_show_fig : bool
            True to call fig.show

        """
        Zs = self.parent.get_Zs()

        p = self.parent.get_pole_pair_number()

        # generate a datamodel for the winding
        wdg = datamodel()

        # generate winding from inputs
        wdg.genwdg(
            Q=Zs,
            P=2 * p,
            m=self.qs,
            layers=self.Nlayer,
            turns=self.Ntcoil,
            w=self.coil_pitch,
        )
        if (
            not isinstance(config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"][0], str)
            and len(config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"][0]) == 4
        ):  # rgba to hex
            config["plt"]["phase_colors"] = [
                "#{:02x}{:02x}{:02x}".format(
                    int(color[0] * 255 * (1 - color[3]) + 255 * color[3]),
                    int(color[1] * 255 * (1 - color[3]) + 255 * color[3]),
                    int(color[2] * 255 * (1 - color[3]) + 255 * color[3]),
                )
                for color in config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]
            ]
        else:
            config["plt"]["phase_colors"] = config_dict["PLOT"]["COLOR_DICT"][
                "PHASE_COLORS"
            ]
        plt = plots._polar_layout_plot(None, None, wdg)
        plt.plot(show=is_show_fig, optimize_overhang=False)
    # -*- coding: utf-8 -*-
    from numpy import zeros


    def reverse_wind_mat(wind_mat):
        """reverse a Winding Matrix along the slot

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the Slot

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, :, ::-1, :]
        if wind_mat.shape[1] == 2:
            wind_mat = wind_mat[:, ::-1, :, :]

        return wind_mat


    def reverse_layer(wind_mat):
        """reverse the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the layer

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, ::-1, :, :]
        wind_mat = wind_mat[::-1, :, :, :]

        return wind_mat


    def change_layer(wind_mat):
        """Change the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with changed layers

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"

        if wind_shape[0] == 1 and wind_shape[1] != 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[:, 0, :, :] = wind_mat[0, :, :, :]
            return wind_mat2
        elif wind_shape[0] != 1 and wind_shape[1] == 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[0, :, :, :] = wind_mat[:, 0, :, :]
            return wind_mat2
        else:
            return wind_mat


    def permute_B_C(wind_mat):
        """Permute B & C phases

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with permuted phases

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"
        assert wind_shape[3] > 2

        wind_mat2 = wind_mat.copy()
        wind_mat2[:, :, :, 1] = wind_mat[:, :, :, 2]
        wind_mat2[:, :, :, 2] = wind_mat[:, :, :, 1]
        return wind_mat2
