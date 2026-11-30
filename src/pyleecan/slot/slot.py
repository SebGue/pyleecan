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
