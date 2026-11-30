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
