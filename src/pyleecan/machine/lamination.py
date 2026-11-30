    # -*- coding: utf-8 -*-


    def get_Ryoke(self):
        """Return the yoke lamination radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Ryoke: float
            The lamination yoke radius [m]

        """

        if self.is_internal:
            return self.Rint
        else:
            return self.Rext
    def get_surfaces_closing(self, sym=1):
        """Return the surfaces needed to close the radii of the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        surf_list : list
            List of the closing surfaces
        """

        # No notch when bore shape
        if self.bore is None:
            return self.get_notches_surf(sym=sym)
        else:
            return list()
    def has_key(self):
        """Check if a there is key in the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        has_key : bool
            True if the Lamination has at least one key
        """

        if self.notch is None:
            return False
        return any([notch.has_key() for notch in self.notch])
    def has_notch(self, is_bore):
        """Check if notches are set on the requested radius

        Parameters
        ----------
        self : Lamination
            A Lamination object
        is_bore : bool
            True check notch on bore radius, else on yoke

        Returns
        -------
        has_notch : bool
            True if notches are set on the requested radius
        """

        if self.notch is None or len(self.notch) == 0:
            return False

        # notch_shape.is_bore = None => Default is True
        if is_bore:
            return any([notch.notch_shape.is_bore in [True, None] for notch in self.notch])
        else:
            return any([notch.notch_shape.is_bore == False for notch in self.notch])
    def has_slot(self, is_bore=True):
        """Return if the lamination has slot on the requested radius
        (notches not taken into account, cf has_notch)

        Parameters
        ----------
        self : Lamination
            A Lamination object
        is_bore : bool
            True check if there are slots on the bore, else yoke

        Returns
        -------
        has_slot : bool
            True if the lamination has slot on the requested radius
        """

        return False
    # -*- coding: utf-8 -*-


    def is_outwards(self):
        """Return if the slot is outwards (on an external lamination) or inwards
        (on an internal lamination)

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        is_outwards: bool
            True if the Lamination is not internal and false if not
        """
        return not self.is_internal
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    from ....Functions.init_fig import init_fig
    from ....Functions.Plot.get_color_legend_from_surface import (
        get_color_legend_from_surface,
    )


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
        is_show_fig=True,
        save_path=None,
        is_winding_connection=False,
    ):
        """Plot the Lamination in a matplotlib fig

        Parameters
        ----------
        self : Lamination
            A Lamination object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        is_lam_only: bool
            True to plot only the lamination (no effect for Lamination object)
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
        is_show_fig : bool
            To call show at the end of the method
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_winding_connection : bool
            True to display winding connections (not used)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """
        (fig, ax, patch_leg, label_leg) = init_fig(fig=fig, ax=ax, shape="rectangle")

        surf_list = self.build_geometry(sym=sym, alpha=alpha, delta=delta)
        patches = list()

        # Color Selection for Surfaces
        for surf in surf_list:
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
        ax.set_xlabel("(m)")
        ax.set_ylabel("(m)")
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")

        # The Lamination is centered in the figure
        Lim = self.Rext * 1.5
        ax.set_xlim(-Lim, Lim)
        ax.set_ylim(-Lim, Lim)

        title = None

        # Adding legend
        if not is_edge_only:
            if self.is_stator:
                title = "Stator without slot"
            else:
                title = "Rotor without slot"
            ax.set_title(title)
            ax.legend(patch_leg, label_leg)
        if is_show_fig:
            fig.show()
        if save_path is not None:
            fig.savefig(save_path)
            plt.close(fig=fig)
        return fig, ax
    from ....Functions.Load.import_class import import_class
    from numpy import pi
    from ....definitions import config_dict
    from matplotlib.patches import Patch

    PATCH_COLOR_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR_ALPHA"]
    ROTOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["ROTOR_COLOR"]
    STATOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["STATOR_COLOR"]


    def plot_preview_notch(self, index, fig=None, ax=None):
        """Preview the position/shape of a notch on the lamination

        Parameters
        ----------
        self : Lamination
            Lamination object
        index : int
            Index of the notch to preview
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        if self.notch is None:
            raise Exception("No notch set")
        if index > len(self.notch) - 1:
            raise Exception(
                "Requested notch index "
                + str(index)
                + ", "
                + str(len(self.notch))
                + " notches were set"
            )
        # Plot the original lamination without notches
        lam = self.copy()
        lam.notch = list()

        fig, ax = lam.plot(
            fig=fig,
            ax=ax,
            is_lam_only=True,
        )

        # Create equivalent LamSlot with notch as slot
        LamSlot = import_class("pyleecan.Classes", "LamSlot")
        lam_notch = LamSlot(
            is_stator=lam.is_stator,
            is_internal=lam.is_internal,
            Rint=lam.Rint,
            Rext=lam.Rext,
            slot=self.notch[index].notch_shape,
        )
        fig, ax = lam_notch.plot(
            fig=fig,
            ax=ax,
            is_edge_only=True,
            edgecolor="r--",
            alpha=-pi / self.notch[index].notch_shape.Zs + self.notch[index].alpha,
        )
        # Setup legend
        if self.is_stator:
            name = "Stator"
            color = STATOR_COLOR
        else:
            name = "Rotor"
            color = ROTOR_COLOR
        patch_leg = [
            Patch(facecolor=color, edgecolor="k"),
            Patch(facecolor=PATCH_COLOR_ALPHA, edgecolor="r", linestyle="--"),
        ]
        label_leg = ["Current " + name, "Notches"]
        ax.set_axis_off()
        ax.legend(patch_leg, label_leg)

        return fig, ax
