    from ....Functions.init_fig import init_fig
    from ....definitions import config_dict

    PATCH_EDGE = config_dict["PLOT"]["COLOR_DICT"]["PATCH_EDGE"]
    PATCH_COLOR = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR"]


    def plot(
        self,
        fig=None,
        ax=None,
        color=PATCH_COLOR,
        edgecolor=PATCH_EDGE,
        is_edge_only=False,
        linestyle=None,
        is_disp_point_ref=False,
        is_disp_line_index=False,
        is_show_fig=True,
    ):
        """Plot the Surface patch in a matplotlib fig

        Parameters
        ----------
        self : Surface
            A Surface object
        fig :
            if None, open a new fig and plot, else add to the
            current one (Default value = None)
        color :
            the color of the patch (Default value = PATCH_COLOR)
        edgecolor :
            the edge color of the patch (Default value = PATCH_EDGE)
        is_edge_only: bool
            To set the transparancy of the face color to 0 and 1 for the edge color
        linestyle : str
            Line style of the edge {'-', '--', '-.', ':', '', (offset, on-off-seq), ...}
        is_disp_point_ref : bool
            True to add the point_ref
        is_disp_line_index : bool
            True to add the index of the lines
        is_show_fig : bool
            To call show at the end of the methods

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax)
        ax.set_xlabel("[m]")
        ax.set_ylabel("[m]")

        patches = self.get_patches(
            color=color, edgecolor=edgecolor, is_edge_only=is_edge_only, linestyle=linestyle
        )
        for patch in patches:
            ax.add_patch(patch)

        if is_disp_point_ref:
            ax.plot(self.point_ref.real, self.point_ref.imag, "kx")

        if is_disp_line_index:
            for ii, line in enumerate(self.get_lines()):
                mid = line.get_middle()
                ax.text(mid.real, mid.imag, str(ii))
        # Axis Setup
        ax.axis("equal")

        if is_show_fig:
            fig.show()
        return fig, ax
    from ....Classes.Segment import Segment
    from ....definitions import PACKAGE_NAME


    def split_line(self, Z1, Z2, is_join=False, prop_dict_join=None):
        """Cut the Surface in two part according to a line defined by two complex
        "Above" is in the coordinate system with Z1 in 0 and Z2 on the X>0 axis

        Parameters
        ----------
        self : Surface
            An Surface object
        Z1 : complex
            First point of the cutting Line
        Z2 : complex
            Second point of the cutting Line
        is_join : bool
            True to join the split_list with Segment on the cutting line
        prop_dict_join : dict
            Property dict to set on the join line

        Returns
        -------
        top_surf, bot_surf : SurfLine
            The two part of the Surface
            (one can be None if the line doesn't cut the surface)
        """

        # Dynamic import to avoid import loop
        module = __import__(PACKAGE_NAME + ".Classes.SurfLine", fromlist=["SurfLine"])
        SurfLine = getattr(module, "SurfLine")

        # Split all the lines of the surface
        lines = self.get_lines()
        top_split_list = list()  # List of line of the top part
        bot_split_list = list()  # List of line of the bot part
        for line in lines:
            line_top, line_bot = line.split_line(
                Z1=Z1,
                Z2=Z2,
                is_join=is_join,
                prop_dict_join=prop_dict_join,
            )
            top_split_list.extend(line_top)
            bot_split_list.extend(line_bot)

        # Create the resulting surface and update ref point
        if len(top_split_list) > 0:
            if is_join:  # Make sure that the surface is closed (if needed)
                top_split_list = join_surf_line(top_split_list, prop_dict_join)
            top_surf = SurfLine(label=self.label, line_list=top_split_list)
            top_surf.comp_point_ref(is_set=True)
        else:
            top_surf = None

        if len(bot_split_list) > 0:
            if is_join:  # Make sure that the surface is closed (if needed)
                bot_split_list = join_surf_line(bot_split_list, prop_dict_join)
            bot_surf = SurfLine(label=self.label, line_list=bot_split_list)
            bot_surf.comp_point_ref(is_set=True)
        else:
            bot_surf = None

        return top_surf, bot_surf


    def join_surf_line(split_list, prop_dict_join):
        """Join the surface to make sur the the surface is closed"""
        final_list = list()
        for ii in range(len(split_list) - 1):
            final_list.append(split_list[ii])
            if abs(split_list[ii].get_end() - split_list[ii + 1].get_begin()) > 1e-6:
                final_list.append(
                    Segment(
                        begin=split_list[ii].get_end(),
                        end=split_list[ii + 1].get_begin(),
                        prop_dict=prop_dict_join,
                    )
                )
        final_list.append(split_list[-1])
        # Add last line
        if abs(split_list[-1].get_end() - split_list[0].get_begin()) > 1e-6:
            final_list.append(
                Segment(
                    begin=split_list[-1].get_end(),
                    end=split_list[0].get_begin(),
                    prop_dict=prop_dict_join,
                )
            )
        return final_list
