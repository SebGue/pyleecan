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
