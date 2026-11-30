    # -*- coding: utf-8 -*-

    from numpy import linspace


    def build_geometry_active(self, Nrad, Ntan, alpha=0, delta=0):
        """Split the slot active area in several zone
        This method assume that the active area is centered on X axis and symetrical
        Otherwise a dedicated build_geometry_active method must be provided

        Parameters
        ----------
        self : Slot
            A Slot object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : Complex
            complex for translation (Default value = 0)

        Returns
        -------
        surf_list:
            List of surface delimiting the active zone

        """

        assert Ntan in [1, 2]

        surf_act = self.get_surface_active()

        # Find the two intersection point with Ox axis
        inter_list = list()
        for line in surf_act.get_lines():
            inter_list.extend(line.intersect_line(0, 100))
        # Remove/Merge intersection that are too close
        duplicate_list = list()
        for ii in range(len(inter_list)):
            for jj in range(ii + 1, len(inter_list)):  # Avoid comparing twice
                if jj not in duplicate_list and abs(inter_list[ii] - inter_list[jj]) < 1e-6:
                    duplicate_list.append(jj)
        for duplicate in duplicate_list[::-1]:
            inter_list.pop(duplicate)

        assert (
            len(inter_list) == 2
        ), "Can't find the two points of the intersection with 0x axis"

        # Sort the intersection points (Ztan1 is closest to the bore)
        if abs(inter_list[0]) < abs(inter_list[1]) and self.is_outwards():
            Ztan1 = inter_list[0]
            Ztan2 = inter_list[1]
        elif abs(inter_list[0]) > abs(inter_list[1]) and self.is_outwards():
            Ztan1 = inter_list[1]
            Ztan2 = inter_list[0]
        elif abs(inter_list[0]) < abs(inter_list[1]) and not self.is_outwards():
            Ztan1 = inter_list[1]
            Ztan2 = inter_list[0]
        elif abs(inter_list[0]) > abs(inter_list[1]) and not self.is_outwards():
            Ztan1 = inter_list[0]
            Ztan2 = inter_list[1]

        # First Tan split
        tan_list = list()
        if Ntan == 2:
            top_surf, bot_surf = surf_act.split_line(
                0, 100, is_join=True, prop_dict_join=None
            )
            tan_list.append(bot_surf)
            tan_list.append(top_surf)
        else:
            tan_list = [surf_act]

        # Rad split
        surf_list = list()
        X_list = linspace(Ztan1, Ztan2, Nrad + 1, True).tolist()[1:-1]
        for ii in range(Ntan):
            surf = tan_list[ii]
            if Nrad > 1:
                for jj in range(Nrad - 1):
                    X = X_list[jj]
                    top_surf, bot_surf = surf.split_line(
                        X - 100j,
                        X + 100j,
                        is_join=True,
                        prop_dict_join=None,
                    )
                    if self.is_outwards():
                        surf_list.append(top_surf)
                        surf = bot_surf
                    else:
                        surf_list.append(bot_surf)
                        surf = top_surf
                # Add the last surface
                surf_list.append(surf)
            else:  # add the radial surfaces without any other cut
                surf_list.append(surf.copy())

        # Set all label
        self.set_label(surf_list, Nrad, Ntan, self.parent.get_label())

        # Apply transformation
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    from numpy import abs as np_abs
    from numpy import imag, pi, exp

    from ....Classes.Arc1 import Arc1
    from ....Functions.labels import BORE_LAB, BOUNDARY_PROP_LAB


    def build_geometry_half_tooth(self, is_top=False, alpha=0, delta=0):
        """Build the geometry of a Half Tooth

        Parameters
        ----------
        self : LamSlot
            a LamSlot object
        is_top : bool
            To select the part of the tooth (X>0 or X <0)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the half tooth including slot base

        """

        # getting Number of Slot
        Zs = self.Zs
        Rbo = self.get_Rbo()

        slot_list = self.build_geometry()
        top_list = list()
        bot_list = list()

        for line in slot_list:
            Zbegin = line.get_begin()
            Zend = line.get_end()
            # append line
            if imag(Zbegin) <= 0 and imag(Zend) <= 0:
                top_list.append(line)
            elif imag(Zbegin) >= 0 and imag(Zend) >= 0:
                bot_list.append(line)
            else:  # The line cross the X axis => split
                # Copy the line (split_half modify the object)
                line2 = type(line)(init_dict=line.as_dict())
                # Split the lines
                line.split_half(is_begin=True)
                line2.split_half(is_begin=False)
                if imag(Zbegin) < 0:
                    top_list.append(line)
                    bot_list.append(line2)
                else:
                    top_list.append(line2)
                    bot_list.append(line)

        # add bore lines
        Zbo = Rbo * exp(-1j * pi / Zs)
        if np_abs(Zbo - top_list[0].get_begin()) > 1e-6:
            top_list.insert(
                0,
                Arc1(
                    Zbo,
                    top_list[0].get_begin(),
                    Rbo,
                    prop_dict={BOUNDARY_PROP_LAB: BORE_LAB},
                ),
            )
        Zbo = Rbo * exp(1j * pi / Zs)
        if np_abs(Zbo - bot_list[-1].get_end()) > 1e-6:
            bot_list.append(
                Arc1(
                    bot_list[-1].get_end(),
                    Zbo,
                    Rbo,
                    prop_dict={BOUNDARY_PROP_LAB: BORE_LAB},
                )
            )

        # Select the lines to return
        if is_top:
            tooth_list = top_list
            T_angle = pi / Zs
        else:
            tooth_list = bot_list
            T_angle = -pi / Zs

        # rotate
        for line in tooth_list:
            line.rotate(alpha + T_angle)

        # translate
        for line in tooth_list:
            line.translate(delta)

        return tooth_list
    # -*- coding: utf-8 -*-


    def check(self):
        """Check that the Slot object is correct

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        None
        """
        pass
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_active_eq(self):
        """Compute the equivalent angle of the active part of the slot
        (Ideal polar shape with the same surface and height)

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        alpha: float
            Average angle of the slot [rad]

        """

        Swind = self.comp_surface_active()
        Hwind = self.comp_height_active()
        Rmw = self.comp_radius_mid_active()
        Rext = Rmw + Hwind / 2
        Rint = Rmw - Hwind / 2

        return Swind * 2 * pi / (pi * Rext**2 - pi * Rint**2)
    # -*- coding: utf-8 -*-

    from numpy import angle


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        line_list = self.build_geometry()
        Z1 = line_list[0].get_begin()
        Z2 = line_list[-1].get_end()

        return angle(Z2) - angle(Z1)
    # -*- coding: utf-8 -*-

    from numpy import array


    def comp_height(self, Ndisc=200):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()

        surf = self.get_surface()

        point_list = surf.discretize(Ndisc)
        point_list = array(point_list)
        if self.is_outwards():
            return max(abs(point_list)) - Rbo
        else:
            return Rbo - min(abs(point_list))
    # -*- coding: utf-8 -*-
    from numpy import array


    def comp_height_active(self, Ndisc=200):
        """Compute the height of the active area

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        surf = self.get_surface_active()

        point_list = surf.discretize(Ndisc)
        point_list = abs(array(point_list))

        return max(point_list) - min(point_list)
    # -*- coding: utf-8 -*-
    from numpy import array


    def comp_height_opening(self, Ndisc=200):
        """Compute the height of the opening area (Hslot - Hactive)

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        Hwind: float
            Height of the opening area [m]

        """

        return self.comp_height(Ndisc=Ndisc) - self.comp_height_active(Ndisc=Ndisc)
    # -*- coding: utf-8 -*-

    from numpy import exp


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]

        """

        Rbo = self.get_Rbo()

        H = self.comp_height()
        Hmag = self.comp_height_active()

        if H < Hmag:
            if self.is_outwards():
                return (Rbo - Hmag + H, Rbo + H)
            else:
                return (Rbo - H, Rbo + Hmag - H)
        else:
            if self.is_outwards():
                return (Rbo, Rbo + H)
            else:
                return (Rbo - H, Rbo)
    # -*- coding: utf-8 -*-


    def comp_radius_mid_active(self):
        """Compute the radius at the middle of the active part of the slot

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        Rmw: float
            Mid active radius [m]

        """

        Rbo = self.get_Rbo()
        Hslot = self.comp_height()
        Hwind = self.comp_height_active()
        if self.is_outwards():
            return Rbo + Hslot - Hwind / 2
        else:
            return Rbo - Hslot + Hwind / 2
    # -*- coding: utf-8 -*-


    def comp_surface(self, Ndisc=200):
        """Compute the Slot total surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        S: float
            Slot total surface [m**2]
        """

        surf = self.get_surface()
        return surf.comp_surface(Ndisc=Ndisc)
    # -*- coding: utf-8 -*-


    def comp_surface_active(self, Ndisc=200):
        """Compute the Slot active surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        S: float
            Slot active surface [m**2]

        """

        surf = self.get_surface_active()

        return surf.comp_surface(Ndisc=Ndisc)
    def comp_surface_opening(self, Ndisc=200):
        """Compute the Slot opening surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """

        surf_list = self.get_surface_opening()

        S = 0
        for surf in surf_list:
            S += surf.comp_surface(Ndisc=Ndisc)
        return S
    def comp_surface_wedges(self, Ndisc=200):
        """Compute the Slot wedges surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        S: float
            Slot wedges surface [m**2]

        """

        surf_list = self.get_surface_wedges()

        S = 0
        for surf in surf_list:
            S += surf.comp_surface(Ndisc=Ndisc)
        return S
    def comp_width(self):
        """Compute the average width of the Slot by dividing its surface by its height

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        W2: float
            Average width of the slot [m]
        """

        S = self.comp_surface()

        H = self.comp_height()

        return S / H
    from numpy import pi


    def comp_width_opening(self, is_curved=False):
        """Compute the average opening width of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object
        is_curved : bool
            width opening curved or straight

        Returns
        -------
        W0: float
            Average opening width of the slot [m] or [rad]
        """

        if is_curved:
            R = self.get_Rbo()
            alpha = self.comp_angle_opening()
            Zs = self.parent.get_Zs()
            return 2 * pi * R / Zs - alpha * R
        else:
            line_list = self.build_geometry()
            Z1 = line_list[0].get_begin()
            Z2 = line_list[-1].get_end()
            return abs(Z2 - Z1)
