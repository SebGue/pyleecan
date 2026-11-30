    # -*- coding: utf-8 -*-

    from numpy import linspace, meshgrid, pi, repeat, sum as np_sum, zeros, mean

    from ....Functions.Winding.comp_cond_function import comp_cond_function


    def comp_wind_function(self, angle=None, Na=2048, alpha_mmf0=0, per_a=1):
        """Computation of the winding function for the lamination.
        By convention a tooth is centered on the X axis

        Parameters
        ----------
        self : LamSlotMultiWind
            A LamSlotMultiWind object
        angle : ndarray
            Space discretization to compute the winding functions
        Na : int
            Number of angular points for the winding function (not used if angle is set)
        alpha_mmf0 : float
            Angle to shift the winding function (Default value = 0)
        per_a : int
            Spatial periodicity factor

        Returns
        -------
        wf: ndarray
            Winding function Matrix (qs,Na)
        """

        # Space discretization
        if angle is None:
            angle = linspace(0, pi * 2 / per_a, Na, endpoint=False)
        else:
            Na = angle.size

        qs = self.winding.qs  # number of phases
        # Number of point on rad and tan direction
        Nrad, Ntan = self.winding.get_dim_wind()
        Zs = self.get_Zs()  # Number of slot
        Zs0 = int(Zs / per_a)

        if self.sym_dict_enforced is not None:
            slot_list = self.slot_list[0:Zs0]
        else:
            slot_list = self.slot_list

        wind_mat = self.winding.get_connection_mat(Zs)
        # sum wind_mat along Nlay_rad axis
        wind_mat = np_sum(wind_mat, axis=0)

        # angle of the center of the slots
        # By convention a tooth is centered on the X axis
        alpha_slot = self.alpha[:Zs0]

        if alpha_mmf0 != 0:
            angle = (angle - alpha_mmf0) % (2 * pi)

        wf = zeros((qs, Na))
        for ii, slot in enumerate(slot_list):
            slot_angle = slot.comp_angle_active_eq()
            slot_opening = slot.comp_angle_opening()
            for n in range(Ntan):
                # [Na, Zs]
                alpha_lay = linspace(
                    -slot_angle / 2, slot_angle / 2, Ntan + 1, endpoint=False
                )[1:]
                Xalpha_slot, Xangle = meshgrid(alpha_slot[ii] + alpha_lay[n], angle)

                Xwind = zeros((1, Zs0, qs))
                Xwind[0, :, :] = wind_mat[n, 0:Zs0, :]
                # Extended winding matrix [Na, Zs, qs]
                Xwind = repeat(Xwind, Na, axis=0)
                # Single winding function in every slot and angle for nth layer [Na, Zs]
                Xwf = -0.5 * comp_cond_function(Xalpha_slot, slot_opening, Xangle)

                for q in range(qs):
                    wf[q, :] += np_sum(Xwind[n, ii, q] * Xwf, axis=1)

        if per_a > 1:
            wf = wf - mean(wf, axis=1)[:, None]

        return wf
    # -*- coding: utf-8 -*-


    def get_pole_pair_number(self):
        """Return the number of pair of pole of the Lamination

        Parameters
        ----------
        self : LamSlotMultiWind
            A LamSlotMultiWind object

        Returns
        -------
        p: int
            Number of pair of pole

        """

        if self.winding is not None:
            return self.winding.p
        else:
            return None
    from matplotlib.patches import Patch
    import matplotlib.pyplot as plt

    from ....Functions.labels import decode_label, WIND_LAB, BAR_LAB
    from ....Functions.Winding.find_wind_phase_color import find_wind_phase_color
    from ....Functions.Winding.gen_phase_list import gen_name
    from ....Functions.init_fig import init_fig
    from ....definitions import config_dict
    from ....Classes.WindingSC import WindingSC
    from ....Functions.Plot.get_color_legend_from_surface import (
        get_color_legend_from_surface,
    )

    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]
    PLUS_HATCH = "++"
    MINUS_HATCH = ".."


    def plot(
        self,
        fig=None,
        ax=None,
        is_lam_only=False,
        sym=1,
        alpha=0,
        delta=0,
        is_edge_only=False,
        edgecolor=None,
        is_add_arrow=False,
        is_display=True,
        is_add_sign=False,
        is_show_fig=True,
        save_path=None,
        win_title=None,
        is_winding_connection=False,
    ):
        """Plot the Lamination with empty Slots in a matplotlib fig

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        is_lam_only: bool
            True to plot only the lamination
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_edge_only: bool
            To plot transparent Patches
        edgecolor:
            Color of the edges if is_edge_only=True
        is_display : bool
            False to return the patches
        is_show_fig : bool
            To call show at the end of the method
        is_winding_connection : bool
            True to display winding connections (not used)

        Returns
        -------
        patches : list
            List of Patches
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        (fig, ax, patch_leg, label_leg) = init_fig(fig=fig, ax=ax, shape="rectangle")

        # getting the number of phases and winding connection matrix
        if self.winding is not None:
            if isinstance(self.winding, WindingSC):  # plot only one phase for WindingSC
                wind_mat = None
                qs = 1
            else:
                try:
                    wind_mat = self.winding.get_connection_mat(self.get_Zs())
                    qs = self.winding.qs
                except:
                    wind_mat = None
                    qs = 1
        else:
            wind_mat = None
            qs = 1

        # Get the LamSlot surface(s)
        surf_list = self.build_geometry(sym=sym, alpha=alpha, delta=delta)
        patches = list()
        for surf in surf_list:
            label_dict = decode_label(surf.label)
            if WIND_LAB in label_dict["surf_type"] or BAR_LAB in label_dict["surf_type"]:
                if not is_lam_only:
                    color, sign = find_wind_phase_color(wind_mat=wind_mat, label=surf.label)
                    if sign == "+" and is_add_sign:
                        hatch = PLUS_HATCH
                    elif sign == "-" and is_add_sign:
                        hatch = MINUS_HATCH
                    else:
                        hatch = None
                    patches.extend(
                        surf.get_patches(
                            color=color,
                            is_edge_only=is_edge_only,
                            hatch=hatch,
                            edgecolor=edgecolor,
                        )
                    )
            else:
                color, legend = get_color_legend_from_surface(surf, is_lam_only)

                if color is not None:
                    patches.extend(
                        surf.get_patches(
                            color=color,
                            is_edge_only=is_edge_only,
                            edgecolor=edgecolor,
                        )
                    )
                if not is_edge_only and legend is not None and legend not in label_leg:
                    label_leg.append(legend)
                    patch_leg.append(Patch(color=color))

        # Display the result
        if is_display:
            (fig, ax, patch_leg, label_leg) = init_fig(fig)
            ax.set_xlabel("(m)")
            ax.set_ylabel("(m)")
            for patch in patches:
                ax.add_patch(patch)

            # Axis Setup
            ax.axis("equal")

            # Window title
            if self.is_stator:
                prefix = "Stator "
            else:
                prefix = "Rotor "
            if (
                win_title is None
                and self.parent is not None
                and self.parent.name not in [None, ""]
            ):
                win_title = self.parent.name + " " + prefix[:-1]
            elif win_title is None:
                win_title = prefix[:-1]
            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(win_title)

            # The Lamination is centered in the figure
            Lim = self.Rext * 1.5
            ax.set_xlim(-Lim, Lim)
            ax.set_ylim(-Lim, Lim)

            # Add the legend
            if not is_edge_only:
                if self.is_stator and "Stator" not in label_leg:
                    ax.set_title("Stator with empty slot")
                elif not self.is_stator and "Rotor" not in label_leg:
                    ax.set_title("Rotor with Winding")
                # Add the winding legend only if needed
                if not is_lam_only:
                    if self.winding is not None:
                        phase_name = [prefix + n for n in gen_name(qs, is_add_phase=True)]
                        for ii in range(qs):
                            if not phase_name[ii] in label_leg and not is_add_sign:
                                # Avoid adding twice the same label
                                index = ii % len(PHASE_COLORS)
                                patch_leg.append(Patch(color=PHASE_COLORS[index]))
                                label_leg.append(phase_name[ii])
                            if not "Phase +" in label_leg and is_add_sign:
                                # Avoid adding twice the same label
                                index = ii % len(PHASE_COLORS)
                                patch_leg.append(
                                    Patch(color=PHASE_COLORS[index], hatch=PLUS_HATCH)
                                )
                                label_leg.append(phase_name[ii] + " +")
                            if not "Phase -" in label_leg and is_add_sign:
                                # Avoid adding twice the same label
                                index = ii % len(PHASE_COLORS)
                                patch_leg.append(
                                    Patch(color=PHASE_COLORS[index], hatch=MINUS_HATCH)
                                )
                                label_leg.append(phase_name[ii] + " -")
                ax.legend(patch_leg, label_leg)

            if save_path is not None:
                fig.savefig(save_path)
                plt.close(fig=fig)
            if is_show_fig:
                fig.show()
            return fig, ax
        else:
            return patches
    from ....Functions.Load.import_class import import_class


    def plot_mmf_unit(self, r_max=100, fig=None, save_path=None, is_show_fig=True):
        """Plot the winding unit mmf as a function of space
        Parameters
        ----------

        self : LamSlotMultiWind
            an LamSlotMultiWind object
        Na : int
            Space discretization
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        is_show_fig : bool
            To call show at the end of the method
        """

        # Call method of LamSlotWind
        LamSlotWind = import_class("pyleecan.Classes", "LamSlotWind")

        LamSlotWind.plot_mmf_unit(
            self, r_max=r_max, fig=fig, save_path=save_path, is_show_fig=is_show_fig
        )
