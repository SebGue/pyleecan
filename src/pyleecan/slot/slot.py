    from ....Functions.Load.import_class import import_class


    def convert_to_SlotUD2(self):
        """Convert the slot to the equivalent SlotUD2

        Parameters
        ----------
        self : Slot
            a Slot object

        Returns
        -------
        new_slot : SlotUD2
            SlotUD2 version of the Slot
        """
        SlotUD2 = import_class("pyleecan.Classes", "SlotUD2")
        new_slot = SlotUD2()
        new_slot.Zs = self.Zs
        new_slot.line_list = self.build_geometry()
        new_slot.active_surf = self.get_surface_active()
        new_slot.split_active_surf_dict = None

        return new_slot
    from ....Methods import ParentMissingError


    def get_is_stator(self):
        """Return True if the parent lamination is stator and False if is a rotor

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        is_stator: bool
            True if the Lamination is a stator and False if not

        """

        if self.parent is not None:
            return self.parent.is_stator
        else:
            raise ParentMissingError("Error: The slot is not inside a Lamination")
    from ....Methods import ParentMissingError


    def get_name_lam(self):
        """Return the name of the parent lamination

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        name: string
            The name of the parent lamination

        """

        if self.parent is not None:
            return self.parent.get_label()
        else:
            return "NoLam"
    from ....Methods import ParentMissingError


    def get_Rbo(self):
        """Return the parent lamination bore radius

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        Rbo: float
            The parent lamination bore radius [m]

        """

        if self.parent is not None:
            if self.is_bore in [True, None]:
                return self.parent.get_Rbo()
            else:
                return self.parent.get_Ryoke()
        else:
            raise ParentMissingError("Error: The slot is not inside a Lamination")
    # -*- coding: utf-8 -*-
    from ....Classes.Arc1 import Arc1
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import DRAW_PROP_LAB


    def get_surface(self):
        """Returns the surface delimiting the slot

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        surface: SurfLine
            A SurfLine object representing the slot

        """
        Rbo = self.get_Rbo()
        curve_list = self.build_geometry()

        # Remove line overlapping with bore/yoke lines (for FEMM)
        for line in curve_list:
            if line.prop_dict is None:
                line.prop_dict = dict()
            line.prop_dict[DRAW_PROP_LAB] = False

        # Add closing Arc
        Zbegin = curve_list[-1].get_end()
        Zend = curve_list[0].get_begin()
        curve_list.append(Arc1(Zbegin, Zend, -Rbo, is_trigo_direction=False))

        surf = SurfLine(line_list=curve_list, label="Slot")
        surf.comp_point_ref(is_set=True)
        return surf
    from numpy import exp, pi

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Methods import ParentMissingError
    from ....Functions.labels import (
        BOUNDARY_PROP_LAB,
        YSR_LAB,
        YSL_LAB,
        YOKE_LAB,
        NO_LAM_LAB,
        TOOTH_LAB,
    )
    from numpy import exp, pi


    def get_surface_tooth(self):
        """Returns the surface delimiting the tooth (including yoke part)

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        surface: SurfLine
            A SurfLine object representing the slot

        """

        if self.parent is not None:
            Ryoke = self.parent.get_Ryoke()
        else:
            raise ParentMissingError("Error: The slot is not inside a Lamination")

        curve_list = list()
        # tooth lines
        top_list = self.build_geometry_half_tooth(is_top=True)
        bot_list = self.build_geometry_half_tooth(is_top=False)
        # Yoke lines
        Z1 = Ryoke * exp(1j * pi / self.Zs)
        Z2 = Ryoke * exp(-1j * pi / self.Zs)
        curve_list.append(
            Segment(top_list[-1].get_end(), Z1, prop_dict={BOUNDARY_PROP_LAB: YSL_LAB})
        )
        if Ryoke > 0:
            curve_list.append(
                Arc1(
                    begin=Z1,
                    end=Z2,
                    radius=-Ryoke,
                    is_trigo_direction=False,
                    prop_dict={BOUNDARY_PROP_LAB: YOKE_LAB},
                )
            )
        curve_list.append(
            Segment(Z2, bot_list[0].get_begin(), prop_dict={BOUNDARY_PROP_LAB: YSR_LAB})
        )
        # Second half of the tooth
        curve_list.extend(bot_list)
        curve_list.extend(top_list)

        if self.parent is not None:
            lam_label = self.parent.get_label()
        else:
            lam_label = NO_LAM_LAB
        label = lam_label + "_" + TOOTH_LAB
        return SurfLine(line_list=curve_list, label=label)
    from ....Functions.labels import WEDGE_LAB


    def get_surface_wedges(self, alpha=0, delta=0):
        """Return the list of surfaces defining the wedges area of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_list : list
            list of surfaces objects
        """

        if hasattr(self, "wedge_type"):
            wedge_type = self.wedge_type
        else:
            wedge_type = 0

        if self.wedge_mat is None:
            return []  # No wedges

        # By default Wedge is the full opening surface
        if wedge_type == 0:
            surf_list = self.get_surface_opening()

        elif wedge_type == 1:
            surf_list = self.get_surface_wedge()

        else:
            raise NotImplementedError

        if self.parent is not None:
            # Adapt label
            lam_lab = self.parent.get_label()
            for surf in surf_list:
                surf.label = lam_lab + "_" + WEDGE_LAB + "_R0-T0-S0"

        # Apply transformation
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    def is_airgap_active(self):
        """Return True if a part or the full active surface is in the airgap

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        is_airgap_active : bool
            True if a part or the full active surface is in the airgap
        """

        return False
    def is_full_pitch_active(self):
        """Returns True if the active surface angular width
        matches the slot pitch (like SlotM17 or SlotM18)
        (used to set Boundary conditions in FEMM airgap)

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        is_full_pitch_active : bool
            True if the active surface angular width matches the slot pitch
        """

        return False
    # -*- coding: utf-8 -*-

    from ....Methods import ParentMissingError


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
        if self.parent is not None:
            if self.is_bore in [True, None]:
                return self.parent.is_outwards()
            else:
                return not self.parent.is_outwards()
        else:
            raise ParentMissingError(
                "Error: The slot is not inside a Lamination or a Notch"
            )
    from ....Functions.init_fig import init_fig
    from ....definitions import config_dict

    ROTOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["ROTOR_COLOR"]
    STATOR_COLOR = config_dict["PLOT"]["COLOR_DICT"]["STATOR_COLOR"]


    def plot(self, fig=None, ax=None, is_show_fig=True):
        """Plot the Slot in a matplotlib fig

        Parameters
        ----------
        self : Slot
            A Slot object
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
        ax.set_xlabel("[m]")
        ax.set_ylabel("[m]")
        ax.set_title("Slot")

        # Add the slot to the fig
        if self.get_is_stator:
            patches = surf.get_patches(color=STATOR_COLOR)
        else:
            patches = surf.get_patch(color=ROTOR_COLOR)
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")
        if is_show_fig:
            fig.show()
        return fig, ax
    from matplotlib.patches import Patch, Polygon
    from numpy import array, exp, pi

    from ....Classes.Material import Material
    from ....definitions import config_dict
    from ....Functions.init_fig import init_fig
    from ....Functions.Plot import dict_2D
    from ....Functions.Winding.gen_phase_list import gen_name

    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]
    WEDGE_COLOR = config_dict["PLOT"]["COLOR_DICT"]["WEDGE_COLOR"]


    def plot_active(
        self,
        wind_mat=None,
        fig=None,
        ax=None,
        is_bar=False,
        is_show_fig=True,
        enforced_default_color=None,
        alpha=0,
        delta=0,
        is_add_wedge=False,
    ):
        """Plot the active area of the lamination according to the wind_mat

        Parameters
        ----------
        self : Slot
            A Slot object
        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the active (Default value = None)
        fig :
            if None, open a new fig and plot, else add to the current
            one (Default value = None)
        is_bar : bool
            To adapt the legend text for squirrel cage bar (Default value = False)
        is_show_fig : bool
            To call show at the end of the method
        enforced_default_color : str
            If not None enforce the active color (when wind_mat is None)
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : Complex
            complex for translation (Default value = 0)
        is_add_wedge : bool
            True to add the wedges surfaces

        Returns
        -------
        None
        """

        if enforced_default_color is None:
            enforced_default_color = PHASE_COLORS[0]

        if wind_mat is None:  # Default : Only one zone monocolor
            Nrad, Ntan, qs = 1, 1, 1
            Zs = self.Zs
        else:
            (Nrad, Ntan, Zs, qs) = wind_mat.shape
        qs_name = gen_name(qs)

        surf_list = self.build_geometry_active(Nrad, Ntan, alpha=alpha, delta=delta)

        patches = list()
        for ii in range(len(surf_list)):
            # Compute the coordinate for one zone
            point_list = list()
            for curve in surf_list[ii].get_lines():
                point_list.extend(curve.discretize().tolist())
            point_list = array(point_list)

            for jj in range(Zs):
                if wind_mat is None or len(surf_list) != Ntan * Nrad:
                    x, y = point_list.real, point_list.imag
                    patches.append(Polygon(list(zip(x, y)), color=enforced_default_color))
                else:
                    # print "Nrad, Ntan, Zs : "+str((ii%Nrad,ii/Nrad,jj))
                    color = get_color(wind_mat, ii % Nrad, ii // Nrad, jj)
                    x, y = point_list.real, point_list.imag
                    patches.append(Polygon(list(zip(x, y)), color=color))
                point_list = point_list * exp(1j * (2 * pi) / self.Zs)

        # Display the result
        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax=ax)
        ax.set_xlabel("[m]")
        ax.set_ylabel("[m]")
        ax.set_title("Winding Pattern")

        # Add wedges
        if is_add_wedge:
            # Add mp blanck wedge wedge for plot
            to_clean = False
            if self.wedge_mat is None:
                self.wedge_mat = Material()
                to_clean = True
            wedge_surf_list = self.get_surface_wedges()
            for surf in wedge_surf_list:
                for ii in range(Zs):
                    surf2 = surf.copy()
                    surf2.rotate(angle=ii * (2 * pi) / self.Zs)
                    surf2.plot(fig=fig, ax=ax, color=WEDGE_COLOR, is_show_fig=False)
            # Remove tmp blanck wedge
            if to_clean:
                self.wedge_mat = None

        # Add the magnet to the fig
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")
        Rbo = self.get_Rbo()

        Lim = Rbo * 1.2
        ax.set_xlim(-Lim, Lim)
        ax.set_ylim(-Lim, Lim)

        # Legend setup
        if wind_mat is None or len(surf_list) != Ntan * Nrad:
            # No winding matrix => Only one zone
            if not is_bar and not ("Winding" in label_leg):
                # Avoid adding twice the same label
                patch_leg.append(Patch(color=PHASE_COLORS[0]))
                label_leg.append("Winding")
            elif is_bar and not ("Rotor bar" in label_leg):
                # Avoid adding twice the same label
                patch_leg.append(Patch(color=PHASE_COLORS[0]))
                label_leg.append("Rotor bar")
        else:  # Add every phase to the legend
            for ii in range(qs):
                if not ("Phase " + qs_name[ii] in label_leg):
                    # Avoid adding twice the same label
                    index = ii % len(PHASE_COLORS)
                    patch_leg.append(Patch(color=PHASE_COLORS[index]))
                    label_leg.append("Phase " + qs_name[ii])

        ax.legend(
            patch_leg,
            label_leg,
            prop={"family": dict_2D["font_name"], "size": dict_2D["font_size_legend"]},
        )

        for item in (
            [ax.xaxis.label, ax.yaxis.label] + ax.get_xticklabels() + ax.get_yticklabels()
        ):
            item.set_fontname(dict_2D["font_name"])
            item.set_fontsize(dict_2D["font_size_label"])
        ax.title.set_fontname(dict_2D["font_name"])
        ax.title.set_fontsize(dict_2D["font_size_title"])

        if is_show_fig:
            fig.show()
        return fig, ax


    def get_color(wind_mat, Nrad, Ntan, Zs):
        """Return the color (corresponding phase) for the zone (Nrad,Ntan,Zs)

        Parameters
        ----------
        wind_mat :
            A matrix [Nrad,Ntan,Zs,qs] representing the winding
        Nrad :
            Zone radial coordinate
        Ntan :
            Zone tagential coordinate
        Zs :
            Zone slot number coordinate

        Returns
        -------
        str
            color: Color of the zone

        """
        A = wind_mat[Nrad, Ntan, Zs, :]
        for zz in range(len(A)):
            if A[zz] != 0:
                return PHASE_COLORS[zz]
        return "w"  # If all the phase are at 0 : the zone is empty => white
    from ....Functions.labels import WIND_LAB


    def set_label(self, surf_list, Nrad, Ntan, lam_label):
        """Set the normalized label on the active surface
        (internal method of build_geometry_active)

        Parameters
        ----------
        self : Slot
            A Slot object
        surf_list : [Surface]
            List of split active surface of the winding (for one slot)
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangential layer
        lam_label : str
            Label of the lamination containing the slot
        """

        index = 0
        for jj in range(Ntan):
            for ii in range(Nrad):
                surf_list[index].label = (
                    lam_label + "_" + WIND_LAB + "_R" + str(ii) + "-T" + str(jj) + "-S0"
                )
                index += 1
