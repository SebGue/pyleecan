    def comp_height(self):
        """Compute the height of the conductor

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        H: float
            Height of the conductor [m]

        """

        return (2 * self.Wins_wire + self.Wwire) * self.Nwppc_rad
    def comp_height_wire(self):
        """Return wire diameter

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        H: float
            Diameter of the wire [m]

        """

        return self.Wwire
    def comp_nb_circumferential_wire(self):
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in circumferential direction

        """

        return self.Nwppc_tan
    def comp_nb_radial_wire(self):
        """Return number of adjacent wires in radial direction

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in radial direction

        """

        return self.Nwppc_rad
    def comp_surface(self):
        """Compute the surface of the conductor

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        S: float
            Surface of the conductor (with insulation) [m**2]

        """

        S = self.comp_height() * self.comp_width()

        return S
    def comp_surface_active(self):
        """Compute the active surface of the conductor

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        Sact = self.Wwire * self.Wwire * self.Nwppc_tan * self.Nwppc_rad

        return Sact
    def comp_width(self):
        """Compute the width of the conductor

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        W: float
            Width of the conductor [m]

        """

        return (2 * self.Wins_wire + self.Wwire) * self.Nwppc_tan
    def comp_width_wire(self):
        """Return wire diameter

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        H: float
            Diameter of the wire [m]

        """

        return self.Wwire
    def is_round_wire(self):
        """Return if wire is round

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        is_round_wire: bool
            is_round_wire is always True since wire is round

        """

        return True
    from ....definitions import config_dict
    from ....Functions.init_fig import init_fig

    COND_COLOR = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"][0].copy()
    INS_COLOR = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"][1].copy()
    # Remove alpha from phases
    COND_COLOR[3] = 1
    INS_COLOR[3] = 1


    def plot(self, is_show_fig=True, fig=None, ax=None):
        """Plot a Conductor in a matplotlib fig

        Parameters
        ----------
        self : CondType13
            A CondType13 object
        is_show_fig : bool
            To call show at the end of the method
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data

        Returns
        -------
        None
        """

        # TODO

        pass

        # patches_list = []

        # # Conductor insulation
        # Wcond = self.comp_width()
        # Hcond = self.comp_height()
        # patches_list.append(Rectangle((0, 0), Wcond, Hcond, color=INS_COLOR))

        # # Wire conductor
        # for ii in range(self.Nwppc_tan):
        #     for jj in range(self.Nwppc_rad):
        #         # Computation of bottom left corner coodinates
        #         x = self.Wins_wire + ii * (self.Wwire + 2 * self.Wins_wire)
        #         y = self.Wins_wire + jj * (self.Hwire + 2 * self.Wins_wire)
        #         patches_list.append(
        #             Rectangle((x, y), self.Wwire, self.Hwire, color=COND_COLOR)
        #         )

        # # Display
        # fig, ax = subplots()
        # for patch in patches_list:
        #     ax.add_patch(patch)

        # # Axis Setup
        # axis("equal")

        # # The conductor is centered
        # ax.set_xlim(0 - Wcond / 10, Wcond * 11.0 / 10.0)
        # ax.set_ylim(0 - Hcond / 10, Hcond * 11.0 / 10.0)

        # # Legend
        # patch_leg = list()  # Symbol
        # label_leg = list()  # Text
        # if self.Wins_wire > 0:
        #     patch_leg.append(Patch(color=INS_COLOR))
        #     label_leg.append("Wire insulation")

        # patch_leg.append(Patch(color=COND_COLOR))
        # label_leg.append("Active wire section")

        # ax.legend(patch_leg, label_leg)
        # if is_show_fig:
        #     fig.show()
        # return fig, ax
    import matplotlib.pyplot as plt
    from numpy import pi, exp
    from ....Functions.init_fig import init_fig
    from ....Classes.Arc1 import Arc1
    from ....Classes.LamSlot import LamSlot
    from ....Classes.Segment import Segment
    from ....definitions import config_dict
    from ....Functions.Plot import (
        ARROW_COLOR,
        ARROW_WIDTH,
        MAIN_LINE_COLOR,
        MAIN_LINE_STYLE,
        MAIN_LINE_WIDTH,
        P_FONT_SIZE,
        SC_FONT_SIZE,
        SC_LINE_COLOR,
        SC_LINE_STYLE,
        SC_LINE_WIDTH,
        TEXT_BOX,
        plot_quote,
    )


    def plot_schematics(
        self,
        is_default=False,
        is_add_schematics=True,
        is_add_main_line=True,
        save_path=None,
        is_show_fig=True,
        fig=None,
        ax=None,
    ):
        """Plot the schematics of the slot

        Parameters
        ----------
        self : CondType13
            A CondType13 object
        is_default : bool
            True: plot default schematics, else use current slot values
        is_add_schematics : bool
            True to display the schematics information (W0, H0...)
        is_add_main_line : bool
            True to display "main lines" (slot opening and 0x axis)
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_show_fig : bool
            To call show at the end of the method
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        """

        # TODO

        pass

        # # Use some default parameter
        # if is_default:
        #     cond = type(self)(
        #         Hwire=10e-3, Wwire=22e-3, Wins_wire=2e-3, Nwppc_rad=3, Nwppc_tan=2
        #     )
        #     cond.plot_schematics(
        #         is_default=False,
        #         is_add_schematics=is_add_schematics,
        #         is_add_main_line=is_add_main_line,
        #         save_path=save_path,
        #         is_show_fig=is_show_fig,
        #     )
        # else:
        #     # Getting the main plot
        #     self.plot(is_show_fig=False)  # center slot on Ox axis
        #     fig = plt.gcf()
        #     ax = plt.gca()

        #     # Adding schematics
        #     if is_add_schematics:
        #         # Wwire
        #         line = Segment(
        #             3 * self.Wins_wire
        #             + self.Wwire
        #             + 1j * (self.Wins_wire + self.Hwire / 2),
        #             3 * self.Wins_wire
        #             + 2 * self.Wwire
        #             + 1j * (self.Wins_wire + self.Hwire / 2),
        #         )
        #         line.plot(
        #             fig=fig,
        #             ax=ax,
        #             color=ARROW_COLOR,
        #             linewidth=ARROW_WIDTH,
        #             label="Wwire",
        #             offset_label=1j * self.Wins_wire,
        #             is_arrow=True,
        #             fontsize=SC_FONT_SIZE,
        #         )
        #         # Hwire
        #         line = Segment(
        #             1j * (3 * self.Wins_wire + self.Hwire)
        #             + (self.Wins_wire + self.Wwire / 2),
        #             1j * (3 * self.Wins_wire + 2 * self.Hwire)
        #             + (self.Wins_wire + self.Wwire / 2),
        #         )
        #         line.plot(
        #             fig=fig,
        #             ax=ax,
        #             color=ARROW_COLOR,
        #             linewidth=ARROW_WIDTH,
        #             label="Hwire",
        #             offset_label=self.Wins_wire,
        #             is_arrow=True,
        #             fontsize=SC_FONT_SIZE,
        #         )
        #         # Wins_wire
        #         line = Segment(
        #             1 * self.Wins_wire
        #             + self.Wwire
        #             + 1j * (2 * self.Wins_wire + self.Hwire * 3 / 2),
        #             3 * self.Wins_wire
        #             + 1 * self.Wwire
        #             + 1j * (2 * self.Wins_wire + self.Hwire * 3 / 2),
        #         )
        #         line.plot(
        #             fig=fig,
        #             ax=ax,
        #             color=ARROW_COLOR,
        #             linewidth=ARROW_WIDTH,
        #             label="Wins_wire",
        #             offset_label=1j * self.Wins_wire,
        #             is_arrow=True,
        #             fontsize=SC_FONT_SIZE,
        #         )
        #         # Nwppc_rad
        #         ax.text(
        #             self.Wins_wire + self.Wwire * 0.2,
        #             self.Wins_wire + self.Hwire * 0.5,
        #             "Nwppc_rad=3",
        #             fontsize=SC_FONT_SIZE,
        #             bbox=TEXT_BOX,
        #         )
        #         # Nwppc_tan
        #         ax.text(
        #             self.Wins_wire + self.Wwire * 0.2,
        #             5 * self.Wins_wire + 2.5 * self.Hwire,
        #             "Nwppc_tan=2",
        #             fontsize=SC_FONT_SIZE,
        #             bbox=TEXT_BOX,
        #         )

        #     if is_add_main_line:
        #         for ii in range(1, self.Nwppc_tan):
        #             line = Segment(
        #                 ii * (self.Wwire + 2 * self.Wins_wire),
        #                 ii * (self.Wwire + 2 * self.Wins_wire) + 1j * self.comp_height(),
        #             )
        #             line.plot(
        #                 fig=fig,
        #                 ax=ax,
        #                 color=MAIN_LINE_COLOR,
        #                 linestyle=MAIN_LINE_STYLE,
        #                 linewidth=MAIN_LINE_WIDTH,
        #             )
        #         for ii in range(1, self.Nwppc_rad):
        #             line = Segment(
        #                 1j * ii * (self.Hwire + 2 * self.Wins_wire),
        #                 1j * ii * (self.Hwire + 2 * self.Wins_wire) + self.comp_width(),
        #             )
        #             line.plot(
        #                 fig=fig,
        #                 ax=ax,
        #                 color=MAIN_LINE_COLOR,
        #                 linestyle=MAIN_LINE_STYLE,
        #                 linewidth=MAIN_LINE_WIDTH,
        #             )

        #     # Zooming and cleaning
        #     W = self.comp_width() * 1.1
        #     H = self.comp_height() * 1.1

        #     plt.axis("equal")
        #     ax.set_xlim(-W * 0.1, W)
        #     ax.set_ylim(-H * 0.1, H)
        #     manager = plt.get_current_fig_manager()
        #     if manager is not None:
        #         manager.set_window_title(type(self).__name__ + " Schematics")
        #     ax.set_title("")
        #     ax.get_legend().remove()
        #     ax.set_axis_off()

        #     # Save / Show
        #     if save_path is not None:
        #         fig.savefig(save_path)
        #         plt.close()

        #     if is_show_fig:
        #         fig.show()
