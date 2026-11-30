    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine


    def get_surface_active(self, alpha=0, delta=0):
        """Return the full winding surface

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_wind: Surface
            Surface corresponding to the Winding Area
        """

        # get the name of the lamination
        st = self.get_name_lam()

        # Create curve list
        curve_list = self.build_geometry()[1:-1]
        curve_list.append(
            Segment(begin=curve_list[-1].get_end(), end=curve_list[0].get_begin())
        )

        # Create surface
        if self.is_outwards():
            Zmid = self.get_Rbo() + self.H0 + self.H1 / 2
        else:
            Zmid = self.get_Rbo() - self.H0 - self.H1 / 2
        surface = SurfLine(
            line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
        )

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface
    import matplotlib.pyplot as plt
    from numpy import pi, exp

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
    from ....Methods import ParentMissingError

    MAGNET_COLOR = config_dict["PLOT"]["COLOR_DICT"]["MAGNET_COLOR"]


    def plot_schematics(
        self,
        is_default=False,
        is_return_default=False,
        is_add_point_label=False,
        is_add_schematics=True,
        is_add_main_line=True,
        type_add_active=True,
        save_path=None,
        is_show_fig=True,
        fig=None,
        ax=None,
    ):
        """Plot the schematics of the slot

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object
        is_default : bool
            True: plot default schematics, else use current slot values
        is_return_default : bool
            True: return the default lamination used for the schematics (skip plot)
        is_add_point_label : bool
            True to display the name of the points (Z1, Z2....)
        is_add_schematics : bool
            True to display the schematics information (W0, H0...)
        is_add_main_line : bool
            True to display "main lines" (slot opening and 0x axis)
        type_add_active : int
            0: No active surface, 1: active surface as winding, 2: active surface as magnet
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_show_fig : bool
            To call show at the end of the method
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the schematics
        ax : Matplotlib.axes.Axes object
            Axis containing the schematics
        -------
        lam : LamSlot
            Default lamination used for the schematics
        """

        # Use some default parameter
        if is_default:
            slot = type(self)(Zs=4, W0=0.02, H0=0.01, H1=0.06, W1=0.04)
            lam = LamSlot(
                Rint=80e-3, Rext=240e-3, is_internal=True, is_stator=False, slot=slot
            )
            if is_return_default:
                return lam
            else:
                return slot.plot_schematics(
                    is_default=False,
                    is_return_default=False,
                    is_add_point_label=is_add_point_label,
                    is_add_schematics=is_add_schematics,
                    is_add_main_line=is_add_main_line,
                    type_add_active=type_add_active,
                    save_path=save_path,
                    is_show_fig=is_show_fig,
                    fig=fig,
                    ax=ax,
                )
        else:
            # Getting the main plot
            if self.parent is None:
                raise ParentMissingError("Error: The slot is not inside a Lamination")
            lam = self.parent
            fig, ax = lam.plot(
                alpha=pi / self.Zs, is_show_fig=False, fig=fig, ax=ax
            )  # center slot on Ox axis
            point_dict = self._comp_point_coordinate()
            if self.is_outwards():
                sign = +1
            else:
                sign = -1

            # Adding point label
            if is_add_point_label:
                for name, Z in point_dict.items():
                    ax.text(
                        Z.real,
                        Z.imag,
                        name,
                        fontsize=P_FONT_SIZE,
                        bbox=TEXT_BOX,
                    )

            # Adding schematics
            if is_add_schematics:
                # W0
                line = Segment(point_dict["Z7"], point_dict["Z2"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W0",
                    offset_label=self.H0 * 0.2,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # W1
                line = Segment(point_dict["Z5"], point_dict["Z4"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W1",
                    offset_label=self.H0 * 0.2,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # H0
                plot_quote(
                    Z1=point_dict["Z1"],
                    Zlim1=point_dict["Z1"].real + 1j * point_dict["Z3"].imag,
                    Zlim2=point_dict["Z3"],
                    Z2=point_dict["Z2"],
                    offset_label=1j * 0.1 * self.W0,
                    fig=fig,
                    ax=ax,
                    label="H0",
                )
                # H1
                line = Segment(point_dict["Z5"], point_dict["Z6"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H1",
                    offset_label=1j * self.W0 * 0.1,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )

            if is_add_main_line:
                # Ox axis
                line = Segment(0, lam.Rext * 1.5)
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Top arc
                line = Arc1(
                    begin=point_dict["Z1"],
                    end=point_dict["Z8"],
                    radius=self.get_Rbo(),
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )

            if type_add_active == 1:
                self.plot_active(fig=fig, ax=ax, is_show_fig=False)
            elif type_add_active == 2:
                self.plot_active(
                    fig=fig, ax=ax, is_show_fig=False, enforced_default_color=MAGNET_COLOR
                )

            # Zooming and cleaning
            W = self.W1 / 2 * 1.3
            Rint, Rext = self.comp_radius()

            ax.axis("equal")
            ax.set_xlim(Rint, Rext)
            ax.set_ylim(-W, W)
            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(type(self).__name__ + " Schematics")
            ax.set_title("")
            ax.get_legend().remove()
            ax.set_axis_off()
            fig.tight_layout()

            # Save / Show
            if save_path is not None:
                fig.savefig(save_path)
                plt.close(fig=fig)

            if is_show_fig:
                fig.show()
            return fig, ax
    # -*- coding: utf-8 -*-

    from numpy import zeros, linspace
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine


    def build_geometry_active(self, Nrad, Ntan, is_simplified=False, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
        is_simplified : bool
            boolean to specify if coincident lines are considered as one or different lines (Default value = False)
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : Complex
            complex for translation (Default value = 0)

        Returns
        -------
        surf_list: list
            List of surface delimiting the winding zone

        """

        # get the name of the lamination
        st = self.get_name_lam()

        [Z12, Z11, Z10, Z9, Z8, Z7, Z6, Z5, Z4, Z3, Z2, Z1] = self._comp_point_coordinate()

        X = linspace(Z8, Z7, Nrad + 1)

        # Nrad+1 and Ntan+1 because 3 points => 2 zones
        Z = zeros((Nrad + 1, Ntan + 1), dtype=complex)
        for ii in range(Nrad + 1):
            Z[ii][:] = linspace(X[ii], X[ii].conjugate(), Ntan + 1)

        assert Z[0][0] == Z8
        assert Z[Nrad][0] == Z7
        assert Z[0][Ntan] == Z5
        assert Z[Nrad][Ntan] == Z6
        Z_8 = Z5 + (self.W2 / 2) + (self.W1 / 2)
        Z_5 = Z5 + (self.W2 / 2) - (self.W1 / 2)
        # We go thought the zone by Rad then Tan, starting by (0,0)
        surf_list = list()
        for jj in range(Ntan):  # jj from 0 to Ntan-1
            for ii in range(Nrad):  # ii from 0 to Nrad-1
                Z1 = Z[ii][jj]
                Z2 = Z[ii][jj + 1]
                Z3 = Z[ii + 1][jj + 1]
                Z4 = Z[ii + 1][jj]
                point_ref = (Z1 + Z2 + Z3 + Z4) / 4
                # With one zone the order would be [Z7,Z4,Z5,Z6]
                if is_simplified:
                    curve_list = list()
                    if ii == 0:
                        if Z1 > Z_8 and Z_5 < Z2 < Z_8:
                            curve_list.append(Segment(Z_8, Z2))
                        elif Z_5 < Z1 < Z_8 and Z_5 < Z2 < Z_8:
                            curve_list.append(Segment(Z1, Z2))
                        elif Z2 < Z_5 and Z_5 < Z1 < Z_8:
                            curve_list.append(Segment(Z1, Z_5))

                    if jj != Ntan - 1:
                        curve_list.append(Segment(Z2, Z3))
                    if ii != Nrad - 1:
                        curve_list.append(Segment(Z3, Z4))
                    label = "Wind_" + st + "_R" + str(ii) + "_T" + str(jj) + "_S0"
                    surface = SurfLine(
                        line_list=curve_list, label=label, point_ref=point_ref
                    )
                    surf_list.append(surface)
                else:
                    curve_list = list()
                    curve_list.append(Segment(Z1, Z2))
                    curve_list.append(Segment(Z2, Z3))
                    curve_list.append(Segment(Z3, Z4))
                    curve_list.append(Segment(Z4, Z1))
                    surface = SurfLine(
                        line_list=curve_list,
                        label="Wind_" + st + "_R" + str(ii) + "_T" + str(jj) + "_S0",
                        point_ref=point_ref,
                    )
                    surf_list.append(surface)

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)
        return surf_list
