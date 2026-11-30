    # -*- coding: utf-8 -*-


    def comp_surface_axial_vent(self):
        """Compute the Lamination axial vent

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Svent: float
            Surface of the Lamination's axial ventilation [m**2]

        """

        if len(self.axial_vent) > 0:
            return sum([vent.comp_surface() * vent.Zh for vent in self.axial_vent])
        else:
            return 0
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surfaces(self):
        """Compute the Lamination surface (Total, Vent).

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Syoke, Steeth, Sslot) [m**2]

        """
        if self.is_internal:
            ext_shape = self.bore
            int_shape = self.yoke
        else:
            ext_shape = self.yoke
            int_shape = self.bore

        # Surface of the external disk
        if ext_shape is not None:
            S_ext = ext_shape.comp_surface()
        else:
            S_ext = (self.Rext**2) * pi
        # Surface of the internal disk
        if int_shape is not None:
            S_int = int_shape.comp_surface()
        else:
            S_int = (self.Rint**2) * pi

        # Surface of lamination without hole
        Slam = S_ext - S_int

        # Surface of the ventilation ducts on the yoke
        Svent = self.comp_surface_axial_vent()

        # Compute notches surfaces
        Snotch = 0
        if self.notch is not None and len(self.notch) > 0:
            for notch in self.notch:
                Snotch += notch.comp_surface()

        return {
            "Slam": Slam - Svent - Snotch,
            "Svent": Svent,
            "Syoke": Slam,
            "Steeth": 0,
            "Sslot": 0,
            "Snotch": Snotch,
        }
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_volumes(self):
        """Compute the volumes of the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        V_dict: dict
            Volume of the Lamination (Vlam, Vvent, Vyoke, Vteeth) [m**3]

        """

        Lf = self.comp_length()  # Include radial ventilation ducts

        S_dict = self.comp_surfaces()
        Vvent = Lf * S_dict["Svent"]
        # L1 is without ventilation ducts (volume to compute masses)
        Vlam = self.L1 * S_dict["Slam"]
        Vyoke = self.L1 * S_dict["Syoke"]
        Vteeth = self.L1 * S_dict["Steeth"]
        return {"Vlam": Vlam, "Vvent": Vvent, "Vyoke": Vyoke, "Vteeth": Vteeth}
    from ....Functions.labels import STATOR_LAB, ROTOR_LAB
    from ....Methods import ParentMissingError


    def get_label(self, is_add_id=True):
        """Return the label of the lamination (Stator-0 for instance)

        Parameters
        ----------
        self : Lamination
            a Lamination object
        is_add_id : bool
            True to add the "-X" part

        Returns
        -------
        label : str
            Label of the lamination

        """

        if self.is_stator:
            label = STATOR_LAB
        else:
            label = ROTOR_LAB

        if is_add_id:
            if self.parent is not None:
                try:
                    lam_list = self.parent.get_lam_list(is_int_to_ext=True, key=label)
                    label += "-" + str(lam_list.index(self))
                except:
                    pass
            # else:
            #     raise ParentMissingError("Error: The slot is not inside a Lamination")

        return label
    from ....Functions.Winding.gen_phase_list import gen_name


    def get_name_phase(self):
        """Return the name of the winding phases

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        name_phase: list
            Empty list

        """
        if (
            not hasattr(self, "winding")
            or self.winding is None
            # or self.winding.conductor is None
        ):
            return list()
        return gen_name(self.winding.qs)
    from ....Functions.Geometry.transform_hole_surf import transform_hole_surf
    from ....Functions.labels import NOTCH_LAB, YSNR_LAB, YSNL_LAB
    from ....Classes.NotchEvenDist import NotchEvenDist
    from ....Functions.Geometry.merge_notch_list import merge_notch_list
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import DRAW_PROP_LAB, BOUNDARY_PROP_LAB

    from numpy import pi, exp


    def get_notches_surf(self, sym):
        """Return the list of surfaces for notches

        Parameters
        ----------
        self : Lamination
            A Lamination object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Return
        ------
        surf_list : list
            list of surfaces needed for the notches
        """

        if self.notch is None:
            self.notch = list()

        # Get all the notch on the bore radius
        notch_list = [notch for notch in self.notch if notch.notch_shape.is_bore]
        if len(notch_list) == 0:
            return list()

        surf_list = list()
        for ii, notch in enumerate(notch_list):
            # Method used for symetry (for now) so only NotchEvenDist
            assert isinstance(notch, NotchEvenDist)
            if notch.has_key():
                continue  # Key surface overlap closing surface
            # Get the original surface
            Nsurf = notch.notch_shape.get_surface()
            Nsurf.label = self.get_label() + "_" + NOTCH_LAB + "_R" + str(ii) + "-T0-S0"
            Nsurf.rotate(angle=notch.alpha)
            # Label definition
            BC_prop_right = self.get_label() + "_" + YSNR_LAB
            BC_prop_left = self.get_label() + "_" + YSNL_LAB
            # Generate all the surfaces (handle cut on sym axis)
            surf_list.extend(
                transform_hole_surf(
                    hole_surf_list=[Nsurf],
                    Zh=notch.notch_shape.Zs,
                    sym=sym,
                    alpha=0,
                    delta=0,
                    is_split=True,
                    BC_prop_right=BC_prop_right,
                    BC_prop_left=BC_prop_left,
                )
            )

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods import NotImplementedYetError


    def get_polar_eq(self):
        """Returns a polar equivalent of the lamination

        Parameters
        ----------
        self : Lamination
            Lamination object

        Returns
        -------
        polar_eq: Lamination
            The polar equivalent of the lamination
        """

        raise NotImplementedYetError("get_polar_eq available only for LamSlotWind for now")

        # A lamination object is already polar (plain cylinder)
        # return type(self)(init_dict=self.as_dict())
    # -*- coding: utf-8 -*-


    def get_Rbo(self):
        """Return the bore lamination radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Rbo: float
            The lamination bore radius [m]

        """

        if self.is_internal:
            return self.Rext
        else:
            return self.Rint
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
