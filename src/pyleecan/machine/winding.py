    # -*- coding: utf-8 -*-
    from numpy import abs, exp, pi, sum, array, linspace
    from ....Methods.Machine.Winding import WindingError


    def comp_winding_factor(self, Harmonics=[1]):
        """Compute the winding factor of phase 1 (asuming symmetry)

        Parameters
        ----------
        self : Winding
            A: Winding object
        Harmonics : list of floats
            list of harmonics to calculate the winding factor

        Returns
        -------
        xi: numpy.ndarray
            winding factor

        Raises
        ------

        """
        if self.parent is None:
            raise WindingError("ERROR: The Winding object must be in a Lamination object.")

        if self.parent.slot is None:
            raise WindingError(
                "ERROR: The Winding object must be in a Lamination object with Slot."
            )

        Zs = self.parent.slot.Zs

        assert Zs > 0, "Zs must be >0"
        assert Zs % 1 == 0, "Zs must be an integer"

        wind_mat = self.get_connection_mat(Zs)
        p = self.p

        # slot electrical angle
        slot_ang = linspace(0, Zs, num=Zs, endpoint=False) * 2 * pi / Zs * p

        phase = 0
        wind_ph1 = sum(wind_mat[:, :, :, phase], (0, 1))
        wind_ref = sum(abs(wind_mat[:, :, :, phase]))

        xi = list()

        for harm in Harmonics:
            xi.append(abs(sum(exp(1j * slot_ang * harm) * wind_ph1)) / wind_ref)

        xi = array(xi)

        return xi
    from ....Functions.Winding.gen_phase_list import gen_name

    ZS_NAME = "Slot Id"
    COIL_NAME = "Ntcoil"
    RAD_NAME = "Rad Layer Id"
    TAN_NAME = "Tan Layer Id"
    SEP = ","


    def export_to_csv(self, file_path=None, is_add_header=True, is_skip_empty=False):
        """Export the winding matrix to a csv file. One matrix for each phase
        Column Slot id, Ntcoil, Rad id, Tan id

        Parameters
        ----------
        self : Winding
            A: Winding object
        file_path : str
            Path to the file to save
        is_add_header : bool
            True to add first line and first column
        is_skip_empty : bool
            True to remove the lines with Ntcoil=0
        """

        # parse file_path
        if file_path[-4:] != ".csv":
            file_path += ".csv"

        # Get matrix
        wind_mat = self.get_connection_mat()
        Nrad = wind_mat.shape[0]
        Ntan = wind_mat.shape[1]
        Zs = wind_mat.shape[2]
        qs = wind_mat.shape[3]

        # Write the file
        csv_txt = ""
        if is_add_header:
            csv_txt = (
                '"'
                + str(wind_mat.shape)
                + '"'
                + SEP
                + ZS_NAME
                + SEP
                + COIL_NAME
                + SEP
                + RAD_NAME
                + SEP
                + TAN_NAME
                + "\n"
            )

        phases = gen_name(qs, is_add_phase=True)
        for ii, name in enumerate(phases):
            Nb_line = 0  # Add header on first line only
            for jj in range(Zs):
                for kk in range(Nrad):
                    for ll in range(Ntan):
                        value = wind_mat[kk, ll, jj, ii]
                        if not (is_skip_empty and wind_mat[kk, ll, jj, ii] == 0):
                            if is_add_header and Nb_line == 0:
                                csv_txt += name + " Layout" + SEP
                            elif is_add_header:
                                csv_txt += SEP
                            csv_txt += str(jj) + SEP
                            csv_txt += str(value) + SEP
                            csv_txt += str(kk) + SEP
                            csv_txt += str(ll) + SEP + "\n"
                            Nb_line += 1
            # Separate each phase by an empty line
            csv_txt += "\n"

        # Write the csv file
        with open(file_path, "w") as csv_file:
            csv_file.write(csv_txt)
    from ....Functions.Winding.reverse_wind_mat import (
        reverse_wind_mat,
        reverse_layer,
        change_layer,
        permute_B_C,
    )
    from ....Functions.Winding.shift_wind_mat import shift_wind_mat


    def get_connection_mat(self, Zs=None, p=None):
        """Get the Winding Matrix

        Parameters
        ----------
        self : Winding
            A: Winding object
        Zs : int
            Number of Slot (Integer >0)
        p : int
            Number of pole pairs (Integer >0)

        Returns
        -------
        wind_mat: numpy.ndarray
            Winding Matrix (1, 1, Zs, qs)


        """

        if self.wind_mat is None:
            self.wind_mat = self.comp_connection_mat(Zs=Zs, p=p)
        elif Zs is not None and self.wind_mat.shape[2] != Zs:
            # Winding matrix is outdated
            self.clean()
            self.wind_mat = self.comp_connection_mat(Zs=Zs, p=p)

        wind_mat = self.wind_mat.copy()
        # Apply the transformations
        if self.is_reverse_wind:
            wind_mat = reverse_wind_mat(wind_mat)
        if self.Nslot_shift_wind not in [0, None]:
            wind_mat = shift_wind_mat(wind_mat, self.Nslot_shift_wind)
        if self.is_reverse_layer:
            wind_mat = reverse_layer(wind_mat)
        if self.is_change_layer:
            wind_mat = change_layer(wind_mat)
        if self.is_permute_B_C:
            wind_mat = permute_B_C(wind_mat)
        return wind_mat
    # -*- coding: utf-8 -*-


    def get_dim_wind(self):
        """Get the two first dimension of the winding matrix

        Parameters
        ----------
        self : Winding
            A Winding object

        Returns
        -------
        (Nrad, Ntan): tuple
            Number of layer in radial and tangential direction

        """

        wind_mat = self.get_connection_mat()

        return wind_mat.shape[0:2]
