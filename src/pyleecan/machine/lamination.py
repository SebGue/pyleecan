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
