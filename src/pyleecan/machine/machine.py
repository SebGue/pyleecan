    from ....Classes.Material import Material


    def get_material_dict(self, path="self", is_unique=False):
        """
        Get the dict of materials contained in a Machine

        Parameters
        ----------
        self : Machine
            A Machine object
        path : str
            prefix to use for material object path
        is_unique : bool
            True each material will only one in the dict

        Returns
        -------
        materials : dict
            dict of materials contained in the object (key="obj path" like self.mat_type)
        """

        mach_mat_dict = get_material(self, path=path)
        if is_unique:
            result = dict()
            name_list = list()
            for key, mat in mach_mat_dict.items():
                if mat.name is not None and mat.name not in name_list:
                    result[key] = mat
                    name_list.append(mat.name)
            return result
        else:
            return mach_mat_dict


    def get_material(obj, path="self"):
        """
        Get the dict of materials contained in a pyleecan object

        Parameters
        ----------
        obj : Pyleecan object

        Returns
        -------
        materials : dict
            dict of materials contained in the object (key=obj path like self.mat_type)
        """
        materials = dict()
        path += "."
        for key, value in obj.as_dict().items():
            # Get an object attribute
            sub_obj = getattr(obj, key)

            # Add it if it's a Material
            if isinstance(sub_obj, Material):
                materials[path + key] = sub_obj

            # Check the sub object if it's a Pyleecan object
            elif isinstance(value, dict) and "__class__" in value:
                materials.update(get_material(sub_obj, path=path + key))
            elif isinstance(value, list):
                for ii, v in enumerate(value):
                    if isinstance(v, dict) and "__class__" in v:
                        materials.update(
                            get_material(sub_obj[ii], path=path + key + "[" + str(ii) + "]")
                        )

        return materials
    # -*- coding: utf-8 -*-


    def get_polar_eq(self):
        """Returns a polar equivalent of the machine

        Parameters
        ----------
        self : Machine
            Machine object

        Returns
        -------
        polar_eq: Machine
            The polar equivalent of the machine
        """

        # Copy the machine
        polar_eq = type(self)(init_dict=self.as_dict())

        polar_eq.rotor = polar_eq.rotor.get_polar_eq()
        polar_eq.stator = polar_eq.stator.get_polar_eq()
        # TODO: polar frame
        return polar_eq
    # -*- coding: utf-8 -*-


    def get_pole_pair_number(self):
        """Returns the number of pole pairs of the machine

        Parameters
        ----------
        self : Machine
            Machine object

        Returns
        -------
        p: int
            Pole pair number of the machine
        """

        # Get list of laminations
        lam_list = self.get_lam_list()
        is_add_id = len(lam_list) > 2

        lam_0 = lam_list.pop()
        p = lam_0.get_pole_pair_number()
        lab_0 = lam_0.get_label(is_add_id=is_add_id)

        # Get pole pair number for all laminations
        for i, lam in enumerate(lam_list):
            # Check that the pole pair number of lam is the same as the previous one
            if lam.get_pole_pair_number() != p:
                raise Exception(
                    "ERROR, "
                    + lam.get_label(is_add_id=is_add_id)
                    + " has a different pole pair number than "
                    + lab_0
                )

        return p
    import matplotlib.pyplot as plt
    from ....Functions.init_fig import init_fig
    from matplotlib.patches import Patch
    from ....definitions import config_dict

    REF_EDGE_COLOR = "k"
    COMP_EDGE_COLOR = "r--"
    PATCH_COLOR_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR_ALPHA"]


    def plot(
        self,
        fig=None,
        ax=None,
        sym=1,
        alpha=0,
        delta=0,
        is_edge_only=False,
        edgecolor=None,
        is_add_arrow=False,
        comp_machine=None,
        comp_legend=None,
        is_show_fig=True,
        save_path=None,
        win_title=None,
        fig_title=None,
        is_max_sym=False,
        is_clean_plot=False,
        is_winding_connection=False,
    ):
        """Plot the Machine in a matplotlib fig

        Parameters
        ----------
        self : Machine
            A Machine object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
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
        comp_machine : Machine
            A machine to plot in transparency on top of the self machine
        comp_legend : str
            Name of the compare machine to set in the legeng (comp_machine != None)
        is_show_fig : bool
            To call show at the end of the method
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        win_title : str
            Name of the Window (default machine name)
        fig_title : str
            Name of the figure (default machine name)
        is_max_sym : bool
            True: overwrite sym parameter with max periodicity of the machine
        is_clean_plot : bool
            True to remove title, legend, axis (only machine on plot with white background)
        is_winding_connection : bool
            True to display winding connections

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        # Get maximum symetry for plot
        if is_max_sym:
            pera, is_apera = self.comp_periodicity_spatial()
            sym = 2 * pera if is_apera else pera

        if edgecolor is None:
            edgecolor = "k"  # Default is black
        (fig, ax, _, _) = init_fig(fig=fig, ax=ax, shape="square")

        # Call each plot method to properly set the legend
        if self.frame is not None:
            self.frame.plot(
                fig=fig,
                ax=ax,
                sym=sym,
                alpha=alpha,
                delta=delta,
                is_edge_only=is_edge_only,
                edgecolor=edgecolor,
                is_show_fig=False,
            )
            Wfra = self.frame.comp_height_eq()
        else:
            Wfra = 0

        # Determin order of plotting parts
        lam_list = self.get_lam_list(is_int_to_ext=True)

        Rext = lam_list[-1].Rext
        for lam in lam_list[::-1]:
            lam.plot(
                fig=fig,
                ax=ax,
                sym=sym,
                alpha=alpha,
                delta=delta,
                is_edge_only=is_edge_only,
                edgecolor=edgecolor,
                is_add_arrow=is_add_arrow,
                is_show_fig=False,
                is_winding_connection=is_winding_connection,
            )

        if lam_list[0].Rint > 0 and self.shaft is not None and self.shaft.Drsh is not None:
            self.shaft.plot(
                fig=fig,
                ax=ax,
                sym=sym,
                alpha=alpha,
                delta=delta,
                is_edge_only=is_edge_only,
                edgecolor=edgecolor,
                is_show_fig=False,
            )

        if comp_machine is not None:
            comp_machine.rotor.plot(
                fig,
                ax,
                sym=sym,
                alpha=alpha,
                delta=delta,
                is_edge_only=True,
                edgecolor=COMP_EDGE_COLOR,
                is_add_arrow=is_add_arrow,
                is_show_fig=is_show_fig,
            )
            comp_machine.stator.plot(
                fig,
                ax,
                sym=sym,
                alpha=alpha,
                delta=delta,
                is_edge_only=True,
                edgecolor=COMP_EDGE_COLOR,
                is_add_arrow=is_add_arrow,
                is_show_fig=is_show_fig,
            )
            patch_leg = [
                Patch(facecolor=PATCH_COLOR_ALPHA, edgecolor="k"),
                Patch(facecolor=PATCH_COLOR_ALPHA, edgecolor="r", linestyle="--"),
            ]
            if comp_legend is None:
                comp_legend = "Compared machine"
            label_leg = ["Reference", comp_legend]
            ax.set_axis_off()
            ax.legend(patch_leg, label_leg)

        ax.set_xlabel("Position along x-axis [m]")
        ax.set_ylabel("Position along y-axis [m]")
        if fig_title is None:
            fig_title = self.name
        ax.set_title(fig_title)

        # Axis Setup
        ax.axis("equal")

        # The Lamination is centered in the figure
        Lim = (Rext + Wfra) * 1.5  # Axes limit for plot
        if sym > 2:
            ax.set_xlim(-Lim * 0.1, Lim)
            ax.set_ylim(-Lim * 0.1, Lim)
        elif sym == 2:
            ax.set_xlim(-Lim, Lim)
            ax.set_ylim(-Lim * 0.1, Lim)
        else:
            ax.set_xlim(-Lim, Lim)
            ax.set_ylim(-Lim, Lim)

        # Set Windows title
        if self.name not in ["", None] and win_title is None:
            win_title = self.name + " plot machine"

        # Clean figure
        if is_clean_plot:
            ax.set_axis_off()
            ax.axis("equal")
            if ax.get_legend() is not None:
                ax.get_legend().remove()
            ax.set_title("")

        if save_path is not None:
            fig.savefig(save_path)
            plt.close(fig=fig)

        if is_show_fig:
            fig.show()

        if win_title:
            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(win_title)
        return fig, ax
    from numpy import pi
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation
    from matplotlib.pyplot import subplots
    from matplotlib.patches import Polygon


    def plot_anim_rotor(self, Nframe, Tanim, Nrot=1, is_loop=True):
        """Plot the machine with an animation of the rotor
        (Internal Rotor for now ?)

        Parameters
        ----------
        self : Machine
            Machine object
        Nframe: int
            Number of frame for the animation
        Tanim : float
            Duration of the animation [ms]
        Nrot : float
            Number of rotation
        is_loop : bool
            True to activate the loop animation
        """

        # Display
        fig, axes = subplots()
        axes.set_xlabel("(m)")
        axes.set_ylabel("(m)")
        axes.set_title("Machine")

        # Axis Setup
        axes.axis("equal")

        # The Lamination is centered in the figure
        Lim = (self.stator.Rext) * 1.5  # Axes limit for plot
        Rsurf = self.rotor.build_geometry(sym=1, alpha=0, delta=0)

        # Rotation angle between each frame
        Dalpha = 2 * pi * Nrot / Nframe

        def init():
            """Create the patches for the first image"""
            Spatches = self.stator.plot(is_display=False)
            Rpatches = self.rotor.plot(is_display=False)
            for patch in Spatches:
                axes.add_patch(patch)
            for patch in Rpatches:
                axes.add_patch(patch)
            return []

        def update_rotor(ii):
            """Rotate and update the rotor patches"""
            for ii in range(len(Rsurf)):
                Rsurf[ii].rotate(Dalpha)
                patches = Rsurf[ii].get_patches()
                for patch in patches:
                    if type(patch) is Polygon:
                        axes.patches[-len(Rsurf) + ii].xy = patch.xy
                # elif type(patch) is Circle:
                #     pass

            axes.set_xlim(-Lim, Lim)
            axes.set_ylim(-Lim, Lim)
            return []

        # Animation definition
        anim = animation.FuncAnimation(
            fig,
            update_rotor,
            init_func=init,
            frames=Nframe,
            interval=Tanim / Nframe,
            blit=True,
            repeat=is_loop,
        )
        plt.show()
    def set_pole_pair_number(self, p):
        """Set the number of pole pairs of the machine

        Parameters
        ----------
        self : Machine
            Machine object
        p: int
            Pole pair number of the machine
        """

        # Set pole pair number for all laminations
        for lam in self.get_lam_list(is_int_to_ext=None):
            try:
                lam.set_pole_pair_number(p)
            except Exception as e:
                raise Exception(
                    "Cannot enforce pole pair number to lamination "
                    + lam.get_label()
                    + ":\n"
                    + str(e)
                )
    from ...Functions.labels import (
        decode_label,
        STATOR_LAB,
        ROTOR_LAB,
        KEY_LAB,
        HOLEM_LAB,
        HOLEV_LAB,
        MAG_LAB,
        LAM_LAB,
        VENT_LAB,
        WEDGE_LAB,
        BAR_LAB,
    )
    from ...definitions import config_dict


    if "WEDGE_COLOR" not in config_dict["PLOT"]["COLOR_DICT"]:
        config_dict["PLOT"]["COLOR_DICT"]["WEDGE_COLOR"] = "y"
    WEDGE_COLOR = config_dict["PLOT"]["COLOR_DICT"]["WEDGE_COLOR"]

    if "KEY_COLOR" not in config_dict["PLOT"]["COLOR_DICT"]:
        config_dict["PLOT"]["COLOR_DICT"]["KEY_COLOR"] = "y"
    KEY_COLOR = config_dict["PLOT"]["COLOR_DICT"]["KEY_COLOR"]

    VENT_COLOR = config_dict["PLOT"]["COLOR_DICT"]["VENT_COLOR"]
    ROTOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["ROTOR_COLOR"]
    STATOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["STATOR_COLOR"]
    MAGNET_COLOR = config_dict["PLOT"]["COLOR_DICT"]["MAGNET_COLOR"]
    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]
    BAR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["BAR_COLOR"]

    PLUS_HATCH = "++"
    MINUS_HATCH = ".."


    def get_color_legend_from_surface(surf, is_lam_only=False):
        """Return the color and legend to use for plot the surface

        Parameters
        ----------
        surf : Surface
            Surfaces on which we want the color and legend
        is_lam_only : bool
            True to plot only the lamination (remove the Winding)

        Returns
        -------
        color : str
            Color to use on the patch
        legend : str
            Legend to display for the surface
        """
        label_dict = decode_label(surf.label)

        if LAM_LAB in label_dict["surf_type"] and STATOR_LAB in label_dict["lam_type"]:
            return STATOR_COLOR, "Stator"

        elif LAM_LAB in label_dict["surf_type"] and ROTOR_LAB in label_dict["lam_type"]:
            return ROTOR_COLOR, "Rotor"

        elif VENT_LAB in label_dict["surf_type"]:
            return VENT_COLOR, None

        # Before will always be ploted
        elif is_lam_only:
            return None, None

        # After will be ploted only if we do not want the lamination only.
        elif HOLEV_LAB in label_dict["surf_type"]:
            return VENT_COLOR, None

        elif HOLEM_LAB in label_dict["surf_type"] or MAG_LAB in label_dict["surf_type"]:
            return MAGNET_COLOR, "Magnet"

        elif WEDGE_LAB in label_dict["surf_type"]:
            return WEDGE_COLOR, "Wedge"

        elif KEY_LAB in label_dict["surf_type"]:
            return KEY_COLOR, "Key"

        elif BAR_LAB in label_dict["surf_type"]:
            return BAR_COLOR, f"{label_dict['lam_type']} Bar"

        else:
            raise Exception(f"Unknown label for plot {surf.label}")
