    # -*- coding: utf-8 -*-

    from numpy import pi, angle, exp

    from ....Classes.Circle import Circle
    from ....Classes.SurfLine import SurfLine
    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def get_Zs(self):
        """Return the number of Slot of the Lamination

        Parameters
        ----------
        self : LamSlot
            a LamSlot object

        Returns
        -------
        Zs : float
            Number of Slot
        """

        if self.slot is None:
            return 0
        else:
            return self.slot.Zs
    def has_magnet(self):
        """Return if LamSlot has magnets

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        has_magnet : bool
            True if LamSlot has magnets
        """

        return (
            hasattr(self, "magnet")
            or hasattr(self, "magnet_north")
            or hasattr(self, "magnet_south")
        )
    def has_slot(self, is_bore=True):
        """Return if the lamination has slot on the requested radius
        (notches not taken into account, cf has_notch)

        Parameters
        ----------
        self : LamSlot
            A LamSlot object
        is_bore : bool
            True check if there are slots on the bore, else yoke

        Returns
        -------
        has_slot : bool
            True if the lamination has slot on the requested radius
        """

        if self.slot is None:
            return False
        if self.slot.is_bore is None:
            self.slot.is_bore = True  # Default value
        return self.slot.Zs != 0 and self.slot.is_bore == is_bore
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
        is_display=True,
        is_show_fig=True,
        is_winding_connection=False,
    ):
        """Plot the Lamination with empty Slots in a matplotlib fig

        Parameters
        ----------
        self : LamSlot
            A LamSlot object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        is_lam_only: bool
            True to plot only the lamination (No effect for LamSlot)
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

        or

        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        (fig, ax, patch_leg, label_leg) = init_fig(fig=fig, ax=ax, shape="rectangle")

        surf_list = self.build_geometry(sym=sym, alpha=alpha, delta=delta)
        patches = list()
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
        if is_display:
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

            # Add the legend
            if not is_edge_only:
                if self.is_stator and "Stator" not in label_leg:
                    ax.set_title("Stator with empty slot")
                elif not self.is_stator and "Rotor" not in label_leg:
                    ax.set_title("Rotor with empty slot")

                ax.legend(patch_leg, label_leg)
            if is_show_fig:
                fig.show()
            return fig, ax
        else:
            return patches
    def set_pole_pair_number(self, p):
        """Set the number of pair of pole of the Lamination

        Parameters
        ----------
        self : LamSlot
            A LamSlot object
        p: int
            Number of pair of pole

        """

        self.slot.Zs = 2 * p
