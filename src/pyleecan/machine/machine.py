    def comp_periodicity_time(self, slip=0):
        """Compute the (anti)-periodicities of the machine in time domain

        Parameters
        ----------
        self : Machine
            A Machine object
        slip: float
            Rotor asynchronous slip

        Returns
        -------
        pert_S : int
            Number of periodicities of the machine over time period (p/felec by default if Nrev is None) in static referential
        is_apert_S : bool
            True if an anti-periodicity is possible after the periodicities (in static referential)
        pert_R : int
            Number of periodicities of the machine over time period (p/felec by default if Nrev is None) in rotating referential
        is_apert_R : bool
            True if an anti-periodicity is possible after the periodicities (in rotating referential)
        """

        if slip == 0:
            # Rotor and fundamental field rotate synchronously

            # In static referential (stator), rotor (anti)-periodicity in spatial domain
            # becomes (anti)-periodicity in time domain
            pert_S, is_apert_S = self.rotor.comp_periodicity_spatial()

            # In rotating referential (rotor), fundamental field is static so there is no anti-periodicity
            # and periodicity is given by stator spatial periodicity
            pert_R, _ = self.stator.comp_periodicity_spatial()
            is_apert_R = False

        else:
            # In case of non-zero slip, rotor and fundamental field rotates asynchronously
            # so there is no (anti)-periodicity in time domain
            pert_S, is_apert_S, pert_R, is_apert_R = 1, False, 1, False

        return pert_S, is_apert_S, pert_R, is_apert_R
    # -*- coding: utf-8 -*-


    def comp_Rgap_mec(self):
        """Returns the radius of the center of the mecanical airgap

        Parameters
        ----------
        self : Machine
            Machine object

        Returns
        -------
        Rgap_mec: float
            Radius of the center of the mecanical airgap [m]

        """
        stator = self.stator
        rotor = self.rotor
        return (stator.comp_radius_mec() + rotor.comp_radius_mec()) / 2
    # -*- coding: utf-8 -*-


    def comp_width_airgap_mag(self):
        """Compute the magnetic airgap (distance beetween the two Lamination)

        Parameters
        ----------
        self: Machine
            A Machine object
        Returns
        -------
        mag_gap: float
            The magnetic airgap [m]

        """

        if self.rotor.is_internal:
            return self.stator.Rint - self.rotor.Rext
        else:
            return self.rotor.Rint - self.stator.Rext
    # -*- coding: utf-8 -*-


    def comp_width_airgap_mec(self):
        """Compute the mechanical airgap (mag_airgap - magnet or ring)

        Parameters
        ----------
        self: Machine
            Machine object
        Returns
        -------
        mec_gap: float
            The mechanical airgap [m]

        """

        if self.rotor.is_internal:
            return self.stator.comp_radius_mec() - self.rotor.comp_radius_mec()
        else:
            return self.rotor.comp_radius_mec() - self.stator.comp_radius_mec()
    from ....Functions.labels import STATOR_LAB, ROTOR_LAB, ROTOR_LAB_S, STATOR_LAB_S


    def get_lam_by_label(self, label):
        """Returns the lamination by its labels. Accepted labels are 'Stator-X' and
        'Rotor-X' with X the number of the lamination starting with 0.
        For convenience also 'Stator' or 'Rotor' are allowed here to get respective first
        stator or rotor lamination.

        Parameters
        ----------
        self : Machine
            Machine object
        label : string
            label of the lamination to return

        Returns
        -------
        lam : Lamination
            Lamination with the given label
        """
        # prepare error message just in case
        err_msg = (
            f"'{label}' is not a valid input argument for label."
            + " Only 'Stator-X' or 'Rotor-X', with X the index, are accepted."
        )

        # Short=>Label conversion
        if STATOR_LAB not in label and ROTOR_LAB not in label:
            label = label.replace(ROTOR_LAB_S, ROTOR_LAB)
            label = label.replace(STATOR_LAB_S, STATOR_LAB)

        # split the label components
        lam_str = label.split("-")

        # if no index is provided append index 0
        if len(lam_str) == 1:
            label += "-0"

        # check that 'Rotor' or 'Stator' is in label
        if lam_str[0] not in [STATOR_LAB, ROTOR_LAB]:
            raise LabelInputError(err_msg)

        # get the requested lamination index
        try:
            index = self.get_lam_list_label().index(label)
        except:
            raise LabelInputError(err_msg)

        # return requested lamination
        return self.get_lam_list(is_int_to_ext=True, key=None)[index]


    class LabelInputError(Exception):
        """ """

        pass
    # -*- coding: utf-8 -*-


    def get_lam_index(self, label):
        """Returns list index of the lamination with the given label
        corresponding to machine.get_lam_list(is_int_to_ext=True, key=None).
        For convenience label 'Stator' or 'Rotor' are allowed here to get respective first
        stator or rotor lamination.

        Parameters
        ----------
        self : Machine
            Machine object

        label : str
            Label of the lamination

        Returns
        -------
        index : int
            List index of the lamination, if label doesn't exists index is None
        """
        # get list of lamination labels
        labels = self.get_lam_list_label()

        # if no index is provided with label append index 0
        if len(label.split("-")) == 1:
            label += "-0"

        # check if label exists
        if label in labels:
            return labels.index(label)
        else:
            return None
    # -*- coding: utf-8 -*-

    from ....Functions.labels import STATOR_LAB, ROTOR_LAB


    def get_lam_list(self, is_int_to_ext=True, key=None):
        """Returns the ordered list of lamination of the machine

        Parameters
        ----------
        self : Machine
            Machine object
        is_int_to_ext : bool
            true to order the list from the inner lamination to the extrenal one
        key : string
            keyword to return only stator or rotor laminations, accepted values are "Stator" or "Rotor" default None to return all

        Returns
        -------
        lam_list : list
            Ordered lamination list, for abstract Machine objects list will be empty
        """
        # Extract all laminations
        lam_list = []
        if hasattr(self, "lam_list"):
            lam_list = self.lam_list
        else:
            if hasattr(self, "stator"):
                lam_list.append(self.stator)
            if hasattr(self, "rotor"):
                lam_list.append(self.rotor)

        # Sort all laminations according to Rint by assuming the lamination are not colliding
        if is_int_to_ext is not None:
            lam_list = sorted(lam_list, key=lambda x: x.Rint, reverse=not is_int_to_ext)

        # Filter the lamination according to key
        if key is not None:
            if key == STATOR_LAB:
                is_stator = True
            elif key == ROTOR_LAB:
                is_stator = False
            else:
                raise KeyInputError(
                    f"'{key}' is not a valid input argument for key (only 'Stator' or 'Rotor' accepted for now)"
                )

            lam_list = [lam for lam in lam_list if lam.is_stator is is_stator]

        return lam_list


    class KeyInputError(Exception):
        """ """

        pass
    # -*- coding: utf-8 -*-
    from ....Functions.labels import STATOR_LAB, ROTOR_LAB


    def get_lam_list_label(self):
        """Returns the ordered (from internal to external) list of lamination labels
        corresponding to machine.get_lam_list(is_int_to_ext=True, key=None)

        Parameters
        ----------
        self : Machine
            Machine object

        Returns
        -------
        label_list : list
            Ordered lamination list, for abstract Machine objects list will be empty
        """

        lam_list = self.get_lam_list(is_int_to_ext=True, key=None)

        label_list = []
        IDs = 0
        IDr = 0
        for lam in lam_list:
            if lam.is_stator:
                label_list.append(STATOR_LAB + "-" + str(IDs))
                IDs += 1
            else:
                label_list.append(ROTOR_LAB + "-" + str(IDr))
                IDr += 1

        return label_list
