    # -*- coding: utf-8 -*-
    from ....Classes.SurfLine import SurfLine
    from ....Classes.SurfRing import SurfRing
    from ....Functions.labels import (
        LAM_LAB,
        BORE_LAB,
        YOKE_LAB,
        RADIUS_PROP_LAB,
        BOUNDARY_PROP_LAB,
    )

    from ....Functions.Geometry.transform_hole_surf import transform_hole_surf


    def build_geometry(self, sym=1, alpha=0, delta=0, is_circular_radius=False):
        """Build the geometry of the Lamination

        Parameters
        ----------
        self : Lamination
            Lamination Object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_circular_radius : bool
            True to add surfaces to "close" the Lamination radii

        Returns
        surf_list : list
            list of surfaces needed to draw the lamination

        """
        # Label setup
        label = self.get_label()
        label_lam = label + "_" + LAM_LAB
        label_bore = label + "_" + LAM_LAB + BORE_LAB
        label_yoke = label + "_" + LAM_LAB + YOKE_LAB
        if self.is_internal:
            label_ext = label_bore
            label_int = label_yoke
        else:
            label_ext = label_yoke
            label_int = label_bore

        # Get Radius lines
        yoke_prop = {RADIUS_PROP_LAB: YOKE_LAB, BOUNDARY_PROP_LAB: label_yoke}
        if self.is_internal:
            if self.Rint > 0:
                int_line = self.build_radius_lines(
                    is_bore=False, sym=sym, is_reversed=True, prop_dict=yoke_prop
                )
            else:
                int_line = []
            ext_line = self.build_radius_lines(
                is_bore=True, sym=sym, prop_dict={RADIUS_PROP_LAB: BORE_LAB}
            )
        else:
            ext_line = self.build_radius_lines(
                is_bore=False, sym=sym, is_reversed=True, prop_dict=yoke_prop
            )
            int_line = self.build_radius_lines(
                is_bore=True, sym=sym, prop_dict={RADIUS_PROP_LAB: BORE_LAB}
            )

        # Add the ventilation ducts if there is any
        surf_list = list()
        vent_surf_list = list()
        if self.axial_vent not in [None, []]:
            for vent in self.axial_vent:
                kwargs = dict(alpha=0, delta=0)
                vent_list = vent.build_geometry(**kwargs)
                surf = transform_hole_surf(
                    hole_surf_list=vent_list, Zh=vent.Zh, sym=sym, is_split=True, **kwargs
                )
                vent_surf_list.extend(surf)
        surf_list.extend(vent_surf_list)

        # Add keys if any
        if self.notch is not None:
            for ii, notch in enumerate(self.notch):
                if notch.has_key():
                    surf_list.extend(notch.build_geometry_key(index=ii, sym=sym))

        # Add the closing surfaces if requested
        if is_circular_radius:
            surf_list.extend(self.get_surfaces_closing(sym=sym))

        # Create the Lamination surfaces
        point_ref = self.comp_point_ref(sym=sym)
        if sym == 1:  # Complete lamination
            ext_surf = SurfLine(label=label_ext, line_list=ext_line, point_ref=point_ref)
            int_surf = SurfLine(label=label_int, line_list=int_line, point_ref=0)
            if self.Rint > 0 and len(ext_line) > 0:
                surf_list.insert(
                    0,
                    SurfRing(
                        out_surf=ext_surf,
                        in_surf=int_surf,
                        label=label_lam,
                        point_ref=point_ref,
                    ),  # First in list for plot
                )
            elif self.Rint == 0 and len(ext_line) > 0:
                surf_list.insert(0, ext_surf)  # First in list for plot
            elif self.Rint == self.Rext:  # No lamination
                pass  # No surface to draw
            elif len(ext_line) == 0:  # (SlotM17)
                pass  # No surface to draw / No lamination
        # Part of the lamination by symmetry
        elif sym != 1 and len(ext_line) > 0 and self.Rint != self.Rext:
            # Get limit point of the yoke side
            if self.is_internal:
                ZTR = ext_line[0].get_begin()  # Top Right
                ZTL = ext_line[-1].get_end()  # Top Left
                if len(int_line) > 0:
                    ZBR = int_line[-1].get_end()  # Bot Right
                    ZBL = int_line[0].get_begin()  # Bot Left
                else:  # Machine without shaft for instance
                    ZBR = None
                    ZBL = None
            else:
                ZTR = ext_line[-1].get_end()  # Top Right
                ZTL = ext_line[0].get_begin()  # Top Left
                if len(int_line) > 0:
                    ZBL = int_line[-1].get_end()  # Bot Left
                    ZBR = int_line[0].get_begin()  # Bot Right
                else:  # Machine without shaft for instance
                    ZBR = None
                    ZBL = None
            right_list, left_list = self.build_yoke_side_line(
                sym=sym, vent_surf_list=vent_surf_list, ZBR=ZBR, ZTR=ZTR, ZBL=ZBL, ZTL=ZTL
            )
            # Create lines
            curve_list = list()
            if self.is_internal:
                curve_list.extend(right_list)
            else:
                curve_list.extend(left_list)
            curve_list.extend(ext_line)
            if self.is_internal:
                curve_list.extend(left_list)
            else:
                curve_list.extend(right_list)
            if self.Rint > 0:
                curve_list.extend(int_line)

            surf_yoke = SurfLine(line_list=curve_list, label=label_lam, point_ref=point_ref)
            surf_list.insert(0, surf_yoke)  # First in list for plot

        # apply the transformation
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    from numpy import exp, pi, angle

    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3
    from ....Functions.Geometry.merge_notch_list import merge_notch_list


    def build_radius_desc(self, is_bore, sym=1):
        """This method returns an ordered description of the slot/notch
        that defines the bore/yoke radius of the lamination
        (Bore/Yoke shape not taken into account by this method, cf build_radius_lines)

        Parameters
        ----------
        self : Lamination
            A Lamination object
        is_bore : bool
            True generate description of bore, else yoke
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        radius_desc : list
            trigo ordered list of dictionary with key:
                "begin_angle" : float [rad]
                "end_angle" : float [rad]
                "obj" : Slot or None
                "lines : lines corresponding to the radius part
                "label" : Radius/Notch/Slot
        """

        # For readibility
        is_notch = self.has_notch(is_bore=is_bore)
        is_slot = self.has_slot(is_bore=is_bore)
        if is_bore:
            R = self.get_Rbo()
        else:
            R = self.get_Ryoke()

        radius_desc = list()
        if not is_notch and not is_slot:
            radius_lines = list()
            if sym == 1:  # Two arcs to avoid angle > 180 deg
                arc1 = Arc3(begin=R, end=-R, is_trigo_direction=True)
                arc2 = Arc3(begin=-R, end=R, is_trigo_direction=True)
                end_angle = 0
                radius_lines.append(arc1)
                radius_lines.append(arc2)
            else:
                end_angle = 2 * pi / sym
                rot = exp(1j * end_angle)
                arc = Arc1(begin=R, end=R * rot, radius=R, is_trigo_direction=True)
                radius_lines.append(arc)
            radius_desc.append(
                {
                    "begin_angle": 0,
                    "end_angle": end_angle,
                    "obj": None,
                    "lines": radius_lines,
                    "label": "Radius",
                }
            )
            return radius_desc

        # Notch/Slot case
        if is_notch:
            # Get all the notch on the selected radius
            notch_list = [
                notch for notch in self.notch if notch.notch_shape.is_bore == is_bore
            ]
            # Get description of first notch
            notch_desc_list = notch_list[0].get_notch_desc_list(sym=sym)
            # If more than one notch, we need to merge and order the description
            for ii in range(len(notch_list) - 1):
                notch_desc_list = merge_notch_list(
                    notch_desc_list, notch_list[ii + 1].get_notch_desc_list(sym=sym)
                )
        else:
            notch_desc_list = list()
        # Get slot description
        if is_slot:
            slot_desc_list = self.get_slot_desc_list(sym=sym, is_bore=is_bore)
        else:
            slot_desc_list = list()
        all_desc_list = merge_notch_list(notch_desc_list, slot_desc_list)

        # Add the radius between each notch/slot
        for ii in range(len(all_desc_list) - 1):
            radius_desc.append(all_desc_list[ii])
            begin = all_desc_list[ii]["end_angle"]
            end = all_desc_list[ii + 1]["begin_angle"]
            if begin != end:  # begin = end for "full slot / no tooth"
                radius_desc.append(
                    {
                        "begin_angle": begin,
                        "end_angle": end,
                        "obj": None,
                        "lines": [
                            Arc1(
                                begin=R * exp(1j * begin),
                                end=R * exp(1j * end),
                                radius=R,
                                is_trigo_direction=True,
                            )
                        ],
                        "label": "Radius",
                    }
                )
        # Add last notch/slot
        radius_desc.append(all_desc_list[-1])
        # Add first and last radius line if required
        if all_desc_list[0]["begin_angle"] > 0:
            if sym == 1 and all_desc_list[-1]["end_angle"] > 2 * pi:
                # Alpha >0, last notch cross Ox
                begin = all_desc_list[-1]["end_angle"] - 2 * pi
                radius_desc.insert(
                    0,
                    {
                        "begin_angle": begin,
                        "end_angle": all_desc_list[0]["begin_angle"],
                        "obj": None,
                        "lines": [
                            Arc1(
                                begin=R * exp(1j * begin),
                                end=R * exp(1j * all_desc_list[0]["begin_angle"]),
                                radius=R,
                                is_trigo_direction=True,
                            )
                        ],
                        "label": "Radius",
                    },
                )
            else:  # Add radius from Ox to first notch
                radius_desc.insert(
                    0,
                    {
                        "begin_angle": 0,
                        "end_angle": all_desc_list[0]["begin_angle"],
                        "obj": None,
                        "lines": [
                            Arc1(
                                begin=R * exp(1j * 0),
                                end=R * exp(1j * all_desc_list[0]["begin_angle"]),
                                radius=R,
                                is_trigo_direction=True,
                            )
                        ],
                        "label": "Radius",
                    },
                )
        if all_desc_list[-1]["end_angle"] < 2 * pi / sym:
            if all_desc_list[0]["begin_angle"] < 0 and sym == 1:
                # Full lamination with slot/notch on Ox
                radius_desc.append(
                    {
                        "begin_angle": all_desc_list[-1]["end_angle"],
                        "end_angle": 2 * pi + all_desc_list[0]["begin_angle"],
                        "obj": None,
                        "lines": [
                            Arc1(
                                begin=R * exp(1j * all_desc_list[-1]["end_angle"]),
                                end=R
                                * exp(1j * (2 * pi + all_desc_list[0]["begin_angle"])),
                                radius=R,
                                is_trigo_direction=True,
                            )
                        ],
                        "label": "Radius",
                    }
                )
            else:
                radius_desc.append(
                    {
                        "begin_angle": all_desc_list[-1]["end_angle"],
                        "end_angle": 2 * pi / sym,
                        "obj": None,
                        "lines": [
                            Arc1(
                                begin=R * exp(1j * all_desc_list[-1]["end_angle"]),
                                end=R * exp(1j * 2 * pi / sym),
                                radius=R,
                                is_trigo_direction=True,
                            )
                        ],
                        "label": "Radius",
                    }
                )
        return radius_desc
    # -*- coding: utf-8 -*-
    from numpy import pi, exp

    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def build_radius_lines(self, is_bore, sym=1, is_reversed=False, prop_dict=None):
        """Create the lines need to draw the selected radius of the Lamination

        Parameters
        ----------
        self : Lamination
            a Lamination object
        is_bore : bool
            True generate lines of bore, else yoke
        is_reversed : bool
            True to return the lines in clockwise oder (reverse begin and end), False trigo
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        prop_dict : dict
            Property dictionary to apply on the radius lines (not on slot/notch)

        Returns
        -------
        radius_lines : list
            list of bore/yoke lines
        """
        # For readibitlity
        is_notch = self.has_notch(is_bore=is_bore)
        is_slot = self.has_slot(is_bore=is_bore)
        if is_bore:
            R = self.get_Rbo()
            is_shape = self.bore is not None
            shape_obj = self.bore
        else:
            R = self.get_Ryoke()
            is_shape = self.yoke is not None
            shape_obj = self.yoke

        if not is_shape:  # Arc or Slot/Notch only
            radius_desc_list = self.build_radius_desc(is_bore=is_bore, sym=sym)
            # Cut lines for sym
            if sym != 1:
                # Cut first desc (if needed)
                if radius_desc_list[0]["begin_angle"] < 0:
                    lines = list()
                    for line in radius_desc_list[0]["lines"]:
                        top_split_list, _ = line.split_line(0, 1)
                        lines.extend(top_split_list)
                    radius_desc_list[0]["begin_angle"] = 0
                    radius_desc_list[0]["lines"] = lines
                # Cut last desc (if needed)
                if radius_desc_list[-1]["end_angle"] > 2 * pi / sym:
                    lines = list()
                    for line in radius_desc_list[-1]["lines"]:
                        _, bot_split_list = line.split_line(0, exp(1j * 2 * pi / sym))
                        lines.extend(bot_split_list)
                    radius_desc_list[-1]["end_angle"] = 2 * pi / sym
                    radius_desc_list[-1]["lines"] = lines
            # Extract the line list
            radius_lines = list()
            for desc_dict in radius_desc_list:
                # Apply prop_dict on Radius only
                if prop_dict is not None and desc_dict["label"] == "Radius":
                    for line in desc_dict["lines"]:
                        if line.prop_dict is None:
                            line.prop_dict = dict()
                        line.prop_dict.update(prop_dict)
                radius_lines.extend(desc_dict["lines"])

        elif is_shape and not is_notch and not is_slot:
            # Bore/Yoke shape only
            radius_lines = shape_obj.get_bore_line()
            if sym > 1:  # Ox cut
                lines = list()
                for line in radius_lines:
                    top_split_list, _ = line.split_line(0, 1)
                    lines.extend(top_split_list)
                radius_lines = lines
            if sym > 2:
                lines = list()
                for line in radius_lines:
                    _, bot_split_list = line.split_line(0, exp(1j * 2 * pi / sym))
                    lines.extend(bot_split_list)
                radius_lines = lines
            # Only radius lines => prop_dict on all lines
            if prop_dict is not None:
                for line in radius_lines:
                    if line.prop_dict is None:
                        line.prop_dict = dict()
                    line.prop_dict.update(prop_dict)
        else:  # Bore/Yoke shape to merge with slot/notch
            radius_desc_list = self.build_radius_desc(is_bore=is_bore, sym=sym)
            radius_lines = shape_obj.merge_slot(
                radius_desc_list, prop_dict=prop_dict, sym=sym
            )

        # Reverse the lines
        if is_reversed:
            radius_lines = radius_lines[::-1]
            for line in radius_lines:
                line.reverse()

        return radius_lines
    from ....Functions.labels import (
        BOUNDARY_PROP_LAB,
        YS_LAB,
        YSR_LAB,
        YSL_LAB,
    )
    from numpy import exp, pi, angle as np_angle

    DELTA = 1e-6
    from ....Classes.Segment import Segment


    def build_yoke_side_line(
        self, sym, vent_surf_list, ZBR=None, ZTR=None, ZBL=None, ZTL=None
    ):
        """Define the Yoke Side lines of a Lamination by taking into account sym and vent

        Parameters
        ----------
        self: Lamination
            a Lamination object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        vent_surf_list :
            List of the ventilation surfaces
        ZBR : Complex
            Yoke Side Limit point Bottom Right
        ZTR : Complex
            Yoke Side Limit point Top Right
        ZBL : Complex
            Yoke Side Limit point Bottom Left
        ZTL : Complex
            Yoke Side Limit point Top Left

        Returns
        -------
        right_list, left_list: ([Line], [Line])
            List of the lines to draw the left and right side of the yoke
        """

        # Find the ventilation lines that collide with the Yoke Side
        inter_line_list_R, inter_line_list_L = list(), list()
        for surf in vent_surf_list:
            for line in surf.get_lines():
                if (
                    line.prop_dict is not None
                    and BOUNDARY_PROP_LAB in line.prop_dict
                    and YS_LAB in line.prop_dict[BOUNDARY_PROP_LAB]
                ):
                    # Find if the line collide on right or left
                    if abs(np_angle(line.get_middle())) < DELTA:
                        inter_line_list_R.append(line)
                    else:
                        inter_line_list_L.append(line)

        # Yoke Limit point
        if ZBR is None:
            alpha = 2 * pi / sym
            ZBR = self.Rint
            ZTR = self.Rext
            ZBL = ZBR * exp(1j * alpha)
            ZTL = ZTR * exp(1j * alpha)

        lam_lab = self.get_label()
        if self.is_internal:
            right_list = merge_line_list(
                ZBR, ZTR, lam_lab + "_" + YSR_LAB, inter_line_list_R
            )
            left_list = merge_line_list(
                ZTL, ZBL, lam_lab + "_" + YSL_LAB, inter_line_list_L
            )
        else:
            left_list = merge_line_list(
                ZBL, ZTL, lam_lab + "_" + YSL_LAB, inter_line_list_L
            )
            right_list = merge_line_list(
                ZTR, ZBR, lam_lab + "_" + YSR_LAB, inter_line_list_R
            )

        return right_list, left_list


    def merge_line_list(Z1, Z2, label, inter_list):
        """Merge the ventilation lines and the yoke side line"""
        is_int_to_ext = abs(Z1) < abs(Z2)
        #  Always number the lines from int to out (to match both sides)
        if not is_int_to_ext:
            Z1, Z2 = Z2, Z1
        # Sort the inter_list by begin (assume that the vents doesn't collide)
        inter_list.sort(key=lambda x: abs(x.get_begin()), reverse=False)
        # Make sure that all the lines are int to ext
        for line in inter_list:
            if abs(line.get_end()) < abs(line.get_begin()):
                line.reverse()

        line_list = list()
        Zb = Z1  # Current Begin
        ii = 0  # Line index
        for line in inter_list:
            line_list.append(
                Segment(
                    Zb,
                    line.get_begin(),
                    prop_dict={BOUNDARY_PROP_LAB: label + "-" + str(ii)},
                )
            )
            ii += 1
            line.prop_dict[BOUNDARY_PROP_LAB] = label + "-" + str(ii)
            ii += 1
            Zb = line.get_end()
        # Add last line (or Z1 to Z2 if no intersection)
        line_list.append(
            Segment(Zb, Z2, prop_dict={BOUNDARY_PROP_LAB: label + "-" + str(ii)})
        )
        # reverse the lines if needed
        if not is_int_to_ext:
            line_list = line_list[::-1]
            for line in line_list:
                line.reverse()

        return line_list
    # -*- coding: utf-8 -*-

    from ....Methods.Machine.Lamination import *


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self :
            A Lamination object

        Returns
        -------
        None

        Raises
        _______
        LC_VentYokeIn
            The ventilation ducts cross the yoke internal radius
        LC_VentYokeOut
            The ventilation ducts cross the yoke external radius
        LC_RadiusError
            The internal radius is greater than the external one


        """

        if self.Rint > self.Rext:
            raise LC_RadiusError("The internal radius is greater than the " "external one")

        for vent in self.axial_vent:
            vent.check()

            # The ventilation duct must be on the yoke
            if vent.Zh > 0:
                if self.is_internal:
                    Rin = self.Rint
                    Rout = self.Rint + self.comp_height_yoke()
                else:
                    Rin = self.Rint + self.comp_height_yoke()
                    Rout = self.Rext

                (Rmin, Rmax) = vent.comp_radius()

                if Rmin < Rin:
                    raise LC_VentYokeIn(
                        "The ventilation ducts cross the yoke " "internal radius"
                    )
                if Rmax > Rout:
                    raise LC_VentYokeOut(
                        "The ventilation ducts cross the yoke " "external radius"
                    )
    from numpy import pi


    def comp_angle_q_axis(self):
        """Compute the angle between the X axis and the first q+ axis
        By convention a "Tooth" is centered on the X axis
        By convention the first magnet is +

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        q_angle = self.comp_angle_d_axis()
        p = self.get_pole_pair_number()
        return q_angle + pi / p / 2
    # -*- coding: utf-8 -*-


    def comp_height_yoke(self):
        """Compute the yoke height

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Hy: float
            yoke height [m]

        """
        return self.Rext - self.Rint
    # -*- coding: utf-8 -*-


    def comp_length(self):
        """Compute the total length of the Lamination (including radial
        ventilations duct)

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Lt: float
            Total Lenght of the Lamination [m]

        """
        if self.Nrvd is None or self.Wrvd is None:
            return self.L1
        else:
            return self.L1 + self.Nrvd * self.Wrvd
    # -*- coding: utf-8 -*-


    def comp_masses(self):
        """Compute the masses of the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        M_dict: dict
            Lamination mass dictionary (Mtot, Mlam, Mteeth, Myoke) [kg]

        """
        rho = self.mat_type.struct.rho
        V_dict = self.comp_volumes()

        M_dict = dict()
        M_dict["Myoke"] = V_dict["Vyoke"] * self.Kf1 * rho
        M_dict["Mteeth"] = V_dict["Vteeth"] * self.Kf1 * rho
        M_dict["Mlam"] = V_dict["Vlam"] * self.Kf1 * rho
        M_dict["Mtot"] = M_dict["Mlam"]

        return M_dict
    # -*- coding: utf-8 -*-

    from ....Classes.OutGeoLam import OutGeoLam


    def comp_output_geo(self):
        """Compute the main geometry output

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        output: OutGeoLam
            Main geometry output of the lamintion

        """

        output = OutGeoLam()
        output.name_phase = self.get_name_phase()
        output.BH_curve = self.mat_type.mag.get_BH()

        return output
    from math import gcd


    def comp_periodicity_duct_spatial(self, per_a, is_antiper_a):
        """Compute the periodity of the axial cooling ducts

        Parameters
        ----------
        self : Lamination
            A Lamination object
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities

        Returns
        -------
        per_a : int
            Spatial periodicity of the lamination including ducts
        is_antiper_a : bool
            Spatial antiperidicity of the lamination including ducts
        """

        # No duct => no impact on sym
        if self.axial_vent in [None, list()]:
            self.axial_vent = list()
            return per_a, is_antiper_a

        # Compute duct periodicity
        per_d = self.axial_vent[0].Zh
        for duct in self.axial_vent[1:]:
            per_d = int(gcd(per_d, duct.Zh))

        # "Merge" lamination and duct periodicity
        if is_antiper_a:
            per = int(gcd(per_d, per_a * 2))
            if per == per_a * 2:  # No impact of vent
                pass
            elif per == per_a:  # Anti per removed
                is_antiper_a = False
            elif per_a % per == 0:
                per_a = per
                is_antiper_a = False
            elif per % 2 == 0:
                per_a = int(per / 2)
                is_antiper_a = True
            else:
                per_a = per
                is_antiper_a = False
        else:
            per_a = int(gcd(per_d, per_a))

        # if hasattr(self, "get_Zs") and hasattr(self, "get_pole_pair_number"):
        #     Zs = self.get_Zs()
        #     p = self.get_pole_pair_number()
        #     if per_a == 1:
        #         is_antiper_a = bool(Zs % 2 == 0)
        #     else:
        #         is_antiper_a = bool(Zs / p % 2 == 0)

        return per_a, is_antiper_a
    from numpy import gcd


    def comp_periodicity_geo(self):
        """Compute the geometric periodicity factor of the lamination

        Parameters
        ----------
        self : lamination
            A lamination object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        if hasattr(self, "get_Zs"):
            Zs = self.get_Zs()

            nb_list = [Zs]
            # account for notches and bore
            if self.notch is not None:
                for notch in self.notch:
                    nb_list.append(notch.comp_periodicity_spatial()[0])

            if self.bore:
                nb_list.append(self.bore.comp_periodicity_spatial()[0])
            if self.yoke:
                nb_list.append(self.yoke.comp_periodicity_spatial()[0])

            # compute the gcd of the list
            if len(nb_list) == 1:
                per_a = nb_list[0]
            else:
                per_a = gcd(nb_list[0], nb_list[1])
                for ii in range(2, len(nb_list)):
                    per_a = gcd(per_a, nb_list[ii])

            nb_list.pop(0)
            is_antiper_a = False

            # Account for duct periodicity
            per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)
            per_a = int(per_a)

        else:
            per_a = None
            is_antiper_a = False

        return per_a, is_antiper_a
    from numpy import gcd


    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : lamination
            A lamination object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        if hasattr(self, "get_Zs") and hasattr(self, "get_pole_pair_number"):
            Zs = self.get_Zs()
            p = self.get_pole_pair_number()

            nb_list = [p, Zs]
            # account for notches and bore
            if self.notch is not None:
                for notch in self.notch:
                    nb_list.append(notch.comp_periodicity_spatial()[0])

            if self.bore:
                nb_list.append(self.bore.comp_periodicity_spatial()[0])
            if self.yoke:
                nb_list.append(self.yoke.comp_periodicity_spatial()[0])

            # compute the gcd of the list
            per_a = gcd(nb_list[0], nb_list[1])
            for ii in range(2, len(nb_list)):
                per_a = gcd(per_a, nb_list[ii])

            nb_list.pop(0)
            is_antiper_a = all([nb / per_a % 2 == 0 for nb in nb_list])

            # Account for duct periodicity
            per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)
            per_a = int(per_a)

        else:
            per_a = None
            is_antiper_a = False

        return per_a, is_antiper_a
    from numpy import exp, pi
    from ....Classes.Arc import Arc


    def comp_point_ref(self, sym=1):
        """Compute coordinates of a point in the lamination
        to assign property in FEA software
        Account for slot, notches and ventilations (TODO)

        Parameters
        ----------
        self : Lamination
            Lamination Object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        point_ref : complex
            Reference point of the lamination

        """

        Rref = self.comp_radius_mid_yoke()

        # Find a radius that doesn't match any ventilation
        if self.axial_vent not in [None, list()]:
            R1, R2 = Rref, Rref
            for vent in self.axial_vent:
                (Rmin, Rmax) = vent.comp_radius()
                R1 = min(R1, Rmin)
                R2 = max(R2, Rmax)
            if self.is_internal:
                Rref = (self.Rint + R1) / 2
            else:
                Rref = (self.Rext + R2) / 2

        # Find an angle without notches on the yoke
        if not self.has_notch(is_bore=False):
            angle = pi / sym
        else:
            yoke_desc_list = self.build_radius_desc(sym=sym, is_bore=False)
            ii = 0
            while (
                ii < len(yoke_desc_list)
                and yoke_desc_list[ii]["label"] != "Radius"
                and (yoke_desc_list[ii]["begin_angle"] < yoke_desc_list[ii]["end_angle"])
            ):
                ii += 1
            angle = (
                yoke_desc_list[ii]["begin_angle"] + yoke_desc_list[ii]["end_angle"]
            ) / 2

        return Rref * exp(1j * angle)
    # -*- coding: utf-8 -*-


    def comp_radius_mec(self):
        """Compute the mechanical radius of the Lamination [m]

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Rmec: float
            Mechanical radius [m]

        """

        if self.is_internal:
            return self.Rext
        else:
            return self.Rint
    def comp_radius_mid_yoke(self):
        """Compute the Lamination middle of the yoke radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Ry: float
            middle of the yoke radius [m]

        """

        Hyoke = self.comp_height_yoke()
        if self.is_internal:
            return self.Rint + Hyoke / 2
        else:
            return self.Rext - Hyoke / 2
