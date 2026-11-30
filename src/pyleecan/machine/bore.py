    def merge_slot_translate(self, radius_desc_list, prop_dict, sym):
        """Merge the Bore shape with notches/slot on the bore/yoke
        Translate method: Translate lines of notch/slot to match the radius of the shape
        technically Keep the slot/notch height by reduicing the yoke height

        Parameters
        ----------
        radius_desc_list : list
            List of dict to describe the bore/yoke radius
        prop_dict : dict
            Property dictionary to apply on the radius lines (not on slot/notch)
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        line_list : list
            List of lines needed to draw the radius
        """

        raise Exception("Not Implemented Yet")
    from ....Functions.init_fig import init_fig
    from ....definitions import config_dict

    ROTOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["ROTOR_COLOR"]
    STATOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["STATOR_COLOR"]


    def plot(self, fig=None, ax=None):
        """Plot the Bore in a matplotlib fig

        Parameters
        ----------
        self : Bore
            A Bore object
        fig :
            if None, open a new fig and plot, else add to the current
            one (Default value = None)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """
        surf = self.get_surface()

        # Display the result
        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax)
        ax.set_xlabel("(m)")
        ax.set_ylabel("(m)")
        ax.set_title("Bore")

        # Add the Bore to the fig
        if self.get_is_stator:
            patches = surf.get_patches(color=STATOR_COLOR)
        else:
            patches = surf.get_patch(color=ROTOR_COLOR)
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")
        fig.show()
        return fig, ax
