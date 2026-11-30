    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        curve_list: list
            Empty list (no lamination, only active surface)

        """

        return list()
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM17 object is correct

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        None
        """
        if self.parent is None:
            raise SlotCheckError("SlotM17 must be inside a lamination")
        if self.Zs != 2:
            raise SlotCheckError("SlotM17 must have p=1")
        if not self.parent.is_internal:
            raise SlotCheckError("SlotM17 must be inside an internal lamination")
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return pi
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.parent.Rext - self.parent.Rint
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        return self.parent.Rext - self.parent.Rint
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return pi / 2 * (self.parent.Rext**2 - self.parent.Rint**2)
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_surface_active(self):
        """Compute the Slot inner active surface (by analytical computation)

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        Swind: float
            Slot inner active surface [m**2]

        """

        return pi / 2 * (self.parent.Rext**2 - self.parent.Rint**2)
    # -*- coding: utf-8 -*-

    from numpy import linspace, zeros

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine


    def get_surface_active(self, alpha=0, delta=0):
        """Return the full active surface

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_act: Surface
            Surface corresponding to the Active Area
        """

        self.check()
        # get the name of the lamination
        st = self.get_name_lam()
        Rext = self.parent.Rext
        Rint = self.parent.Rint

        Z1 = -Rext * 1j
        Z2 = Rext
        Z3 = Rext * 1j
        curve_list = list()
        curve_list.append(Arc1(Z1, Z2, Rext, True))
        curve_list.append(Arc1(Z2, Z3, Rext, True))
        if Rint == 0:
            curve_list.append(Segment(Z3, Z1))
        else:
            Z4 = Rint * 1j
            Z5 = Rint
            Z6 = -Rint * 1j
            curve_list.append(Segment(Z3, Z4))
            curve_list.append(Arc1(Z4, Z5, -Rint, False))
            curve_list.append(Arc1(Z5, Z6, -Rint, False))
            curve_list.append(Segment(Z6, Z1))

        surface = SurfLine(
            line_list=curve_list,
            label="Wind_" + st + "_R0_T0_S0",
            point_ref=Rint + (Rext - Rint) / 2,
        )

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface
    def is_airgap_active(self):
        """Return True if a part or the full active surface is in the airgap

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        is_airgap_active : bool
            True if a part or the full active surface is in the airgap
        """

        return True
    from numpy import pi


    def is_full_pitch_active(self):
        """Returns True if the active surface angular width
        matches the slot pitch (like SlotM17 or SlotM18)
        (used to set Boundary conditions in FEMM airgap)

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        is_full_pitch_active : bool
            True if the active surface angular width matches the slot pitch
        """

        return True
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
        self : SlotM17
            A SlotM17 object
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
            slot = type(self)(Zs=2)
            lam = LamSlot(
                Rint=0.05, Rext=0.135, is_internal=True, is_stator=False, slot=slot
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

            # Adding schematics
            if is_add_schematics:
                # Rext
                line = Segment(0, lam.Rext * exp(1j * pi / 4))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="Rext",
                    offset_label=0.2 * lam.Rext,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # Rint
                line = Segment(0, lam.Rint * exp(1j * 7 * pi / 4))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="Rint",
                    offset_label=0.2 * lam.Rint,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )

            if is_add_main_line:
                # Ox axis
                line = Segment(-lam.Rext * 2.5, lam.Rext * 2.5)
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
            W = lam.Rext * 1.1

            ax.axis("equal")
            ax.set_xlim(-W, W)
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
