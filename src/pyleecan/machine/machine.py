    # -*- coding: utf-8 -*-


    def build_geometry(self, sym=1, alpha=0, delta=0):
        """Build the geometry of the machine

        Parameters
        ----------
        self : Machine
            Machine object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the lamination

        """
        surf_list = list()

        if self.frame is not None:
            surf_list.extend(self.frame.build_geometry(sym=sym, alpha=alpha, delta=delta))

        if self.rotor.is_internal:
            # Adding the list of surfaces of the stator
            surf_list.extend(self.stator.build_geometry(sym=sym, alpha=alpha, delta=delta))
            # Adding the list of surfaces of the rotor
            surf_list.extend(self.rotor.build_geometry(sym=sym, alpha=alpha, delta=delta))
            # Add the shaft only for Internal Rotor
            if self.rotor.Rint > 0:
                surf_list.extend(
                    self.shaft.build_geometry(sym=sym, alpha=alpha, delta=delta)
                )
        else:
            # Adding the list of surfaces of the rotor
            surf_list.extend(self.rotor.build_geometry(sym=sym, alpha=alpha, delta=delta))
            # Adding the list of surfaces of the stator
            surf_list.extend(self.stator.build_geometry(sym=sym, alpha=alpha, delta=delta))

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods.Machine import MachineCheckError


    def check(self):
        """Check that the Machine object is correct

        Parameters
        ----------
        self :
            A Machine object

        Returns
        -------
        None

        Raises
        _______
        MC_AbstractError
            Machine is an abstract class
        MC_StatorNotStator
            self.stator.is_stator must be True
        MC_RotorIsStator
            self.rotor.is_stator must be False
        MC_BothInternal
            self.rotor.is_internal and self.rotor.is_internal can't be both True
        MC_BothExternal
            self.rotor.is_internal and self.rotor.is_internal can't be both False
        MC_RotorDontFit
            The Rotor is too big to fit in the Stator
        MC_ShaftTooBig
            The Shaft is too big to fit in the Rotor
        MC_ShaftTooSmall
            The Shaft is too small to fit in the Rotor
        MC_MecAirgapError
            The Stator and the rotor don't fit because of magnet or short circuit ring
        """

        if type(self).__name__ == "Machine":
            raise MC_AbstractError("Machine is an abstract class")

        if not self.stator.is_stator:
            raise MC_StatorNotStator("self.stator.is_stator must be True")

        if self.rotor.is_stator:
            raise MC_RotorIsStator("self.rotor.is_stator must be False")

        if self.rotor.is_internal and self.stator.is_internal:
            raise MC_BothInternal(
                "self.rotor.is_internal and " "self.rotor.is_internal can't be both True"
            )

        if (not self.rotor.is_internal) and (not self.stator.is_internal):
            raise MC_BothExternal(
                "self.rotor.is_internal and " "self.rotor.is_internal can't be both False"
            )

        if self.rotor.is_internal:
            if self.rotor.Rext > self.stator.Rint:
                raise MC_RotorDontFit("The Rotor is too big to fit in the Stator")
            if self.shaft.Drsh / 2.0 > self.rotor.Rint:
                raise MC_ShaftTooBig("The Shaft is too big to fit in the Rotor")
            if self.shaft.Drsh / 2.0 < self.rotor.Rint:
                raise MC_ShaftTooSmall("The Shaft is too small to fit in the " "Rotor")
        else:
            if self.stator.Rext > self.rotor.Rint:
                raise MC_StatorDontFit("The Stator is too big to fit in the Rotor")

        if self.comp_width_airgap_mec() <= 0:
            raise MC_MecAirgapError(
                "The Stator and the rotor don't fit because "
                "of magnet or short circuit ring"
            )

        self.rotor.check()
        self.stator.check()


    class MC_AbstractError(MachineCheckError):
        """ """

        pass


    class MC_StatorNotStator(MachineCheckError):
        """ """

        pass


    class MC_RotorIsStator(MachineCheckError):
        """ """

        pass


    class MC_BothInternal(MachineCheckError):
        """ """

        pass


    class MC_BothExternal(MachineCheckError):
        """ """

        pass


    class MC_RotorDontFit(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        stator


        """

        pass


    class MC_StatorDontFit(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        rotor


        """

        pass


    class MC_ShaftTooBig(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        rotor


        """

        pass


    class MC_ShaftTooSmall(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        rotor


        """

        pass


    class MC_MecAirgapError(MachineCheckError):
        """ """

        pass
    def comp_angle_rotor_initial(self):
        """Set rotor initial angle as 0

        Parameters
        ----------
        self : Machine
            A: Machine object

        Returns
        -------
        angle_rotor_initial: float
            rotor initial angle set to 0 [rad]
        """

        return 0
    def comp_desc_dict(self):
        """Compute a dictionary with the main parameters/output of the machine

        Parameters
        ----------
        self : Machine
            A Machine object

        Returns
        -------
        desc_dict: list
            list of dictionary containing the main parameters of the machine
        """

        desc_dict = list()

        # Machine Type
        desc_str = self.get_machine_type()
        desc_dict.append(
            dict(
                {
                    "name": "Type",
                    "path": "type(machine)",
                    "verbose": "Machine Type",
                    "type": str,
                    "unit": "",
                    "is_input": False,
                    "value": desc_str.split(" ")[0],
                }
            )
        )
        # Zs
        desc_dict.append(
            dict(
                {
                    "name": "Zs",
                    "path": "machine.stator.slot.Zs",
                    "verbose": "Stator slot number",
                    "type": int,
                    "unit": "",
                    "is_input": True,
                    "value": self.stator.slot.Zs,
                }
            )
        )
        # p
        desc_dict.append(
            dict(
                {
                    "name": "p",
                    "path": "machine.stator.winding.p",
                    "verbose": "Pole pair number",
                    "type": int,
                    "unit": "",
                    "is_input": True,
                    "value": self.stator.get_pole_pair_number(),
                }
            )
        )
        # is_inner_rotor
        if self.rotor.is_internal:
            inner = "Internal Rotor"
        else:
            inner = "External Rotor"
        desc_dict.append(
            dict(
                {
                    "name": "Topology",
                    "path": "machine.rotor.is_internal",
                    "verbose": "Topology",
                    "type": str,
                    "unit": "",
                    "is_input": False,
                    "value": inner,
                }
            )
        )
        # qs
        desc_dict.append(
            dict(
                {
                    "name": "qs",
                    "path": "machine.stator.winding.qs",
                    "verbose": "Stator phase number",
                    "type": int,
                    "unit": "",
                    "is_input": True,
                    "value": self.stator.winding.qs,
                }
            )
        )
        # Stator winding resistance
        try:
            Rwind = self.stator.comp_resistance_wind()
        except Exception:
            Rwind = None
        desc_dict.append(
            dict(
                {
                    "name": "Rwinds",
                    "path": "machine.stator.comp_resistance_wind()",
                    "verbose": "Stator winding resistance",
                    "type": float,
                    "unit": "Ohm",
                    "is_input": False,
                    "value": Rwind,
                }
            )
        )

        # Machine masses
        try:
            M_dict = self.comp_masses()
            Mmach = M_dict["All"]
        except Exception:
            M_dict = None
            Mmach = None
        desc_dict.append(
            dict(
                {
                    "name": "Mmachine",
                    "path": "machine.comp_masses()['All']",
                    "verbose": "Machine total mass",
                    "type": float,
                    "unit": "kg",
                    "is_input": False,
                    "value": Mmach,
                }
            )
        )

        # Stator lamination mass
        if M_dict is not None and "Stator-0" in M_dict and "Mlam" in M_dict["Stator-0"]:
            Mslam = M_dict["Stator-0"]["Mlam"]
        else:
            Mslam = None
        desc_dict.append(
            dict(
                {
                    "name": "Mslam",
                    "path": "machine.comp_masses()['Stator-0']['Mlam']",
                    "verbose": "Stator lamination mass",
                    "type": float,
                    "unit": "kg",
                    "is_input": False,
                    "value": Mslam,
                }
            )
        )

        # Stator winding mass
        if M_dict is not None and "Stator-0" in M_dict and "Mwind" in M_dict["Stator-0"]:
            Mswind = M_dict["Stator-0"]["Mwind"]
        else:
            Mswind = None
        desc_dict.append(
            dict(
                {
                    "name": "Mswind",
                    "path": "machine.comp_masses()['Stator-0']['Mwind']",
                    "verbose": "Stator winding mass",
                    "type": float,
                    "unit": "kg",
                    "is_input": False,
                    "value": Mswind,
                }
            )
        )

        # Rotor lamination mass
        if M_dict is not None and "Rotor-0" in M_dict and "Mlam" in M_dict["Rotor-0"]:
            Mrlam = M_dict["Rotor-0"]["Mlam"]
        else:
            Mrlam = None
        desc_dict.append(
            dict(
                {
                    "name": "Mrlam",
                    "path": "machine.comp_masses()['Rotor-0']['Mlam']",
                    "verbose": "Rotor lamination mass",
                    "type": float,
                    "unit": "kg",
                    "is_input": False,
                    "value": Mrlam,
                }
            )
        )

        # Rotor winding mass only if necessary
        if M_dict is not None and "Rotor-0" in M_dict and "Mwind" in M_dict["Rotor-0"]:
            Mrwind = M_dict["Rotor-0"]["Mwind"]
            desc_dict.append(
                dict(
                    {
                        "name": "Mrwind",
                        "path": "machine.comp_masses()['Rotor-0']['Mwind']",
                        "verbose": "Rotor winding mass",
                        "type": float,
                        "unit": "kg",
                        "is_input": False,
                        "value": Mrwind,
                    }
                )
            )

        # Magnet mass only if necessary
        if M_dict is not None and "Rotor-0" in M_dict and "Mmag" in M_dict["Rotor-0"]:
            Mmag = M_dict["Rotor-0"]["Mmag"]
            desc_dict.append(
                dict(
                    {
                        "name": "Mmag",
                        "path": "machine.comp_masses()['Rotor-0']['Mmag']",
                        "verbose": "Rotor magnet mass",
                        "type": float,
                        "unit": "kg",
                        "is_input": False,
                        "value": Mmag,
                    }
                )
            )

        # Shaft mass only if necessary
        if M_dict is not None and "Shaft" in M_dict:
            Mshaft = M_dict["Shaft"]
            desc_dict.append(
                dict(
                    {
                        "name": "Mshaft",
                        "path": "machine.comp_masses()['Shaft']",
                        "verbose": "Shaft mass",
                        "type": float,
                        "unit": "kg",
                        "is_input": False,
                        "value": Mshaft,
                    }
                )
            )

        return desc_dict
    # -*- coding: utf-8 -*-


    def comp_length_airgap_active(self):
        """Compute the airgap active length

        Parameters
        ----------
        self : Machine
            A Machine object

        Returns
        -------
        Lgap: float
            Airgap active length [m]

        """

        return min(self.rotor.L1, self.stator.L1)
    # -*- coding: utf-8 -*-


    def comp_masses(self):
        """Compute the masses of the machine
        - Mmach : Mass total [kg]
        - Mfra : Mass of the Frame [kg]
        - Msha : Mass of the Shaft [kg]
        - Mrot : Mass dictionary of the rotor masses
        - Msta : Mass dictionary of the stator masses

        Parameters
        ----------
        self : Machine
            A Machine object

        Returns
        -------
        M_dict: dict
            A dictionary of the Machine's masses (Mmach, Msha,
            Mfra, Mrot, Msta) [kg]

        """

        M_dict = dict()
        if self.frame is None:
            M_dict["Frame"] = 0
        else:
            M_dict["Frame"] = self.frame.comp_mass()

        if self.shaft is None:
            M_dict["Shaft"] = 0
        else:
            M_dict["Shaft"] = self.shaft.comp_mass()

        Mlam = 0
        for lam in self.get_lam_list():
            M = lam.comp_masses()
            M_dict[lam.get_label()] = M
            Mlam += M["Mtot"]

        Mtot = M_dict["Frame"] + M_dict["Shaft"] + Mlam
        M_dict["All"] = Mtot
        return M_dict
    # -*- coding: utf-8 -*-

    from ....Classes.OutGeo import OutGeo


    def comp_output_geo(self):
        """Compute the main geometry output

        Parameters
        ----------
        self : Machine
            A Machine object

        Returns
        -------
        output: OutGeo
            Main geometry output of the machine

        """

        output = OutGeo()
        output.Wgap_mec = self.comp_width_airgap_mec()
        output.Wgap_mag = self.comp_width_airgap_mag()
        output.Rgap_mec = self.comp_Rgap_mec()
        output.Lgap = self.comp_length_airgap_active()

        output.stator = self.stator.comp_output_geo()
        output.rotor = self.rotor.comp_output_geo()

        return output
    from numpy import gcd


    def comp_periodicity_spatial(self):
        """Compute the (anti)-periodicities of the machine in space domain

        Parameters
        ----------
        self : Machine
            A Machine object

        Returns
        -------
        pera : int
            Number of spatial periodicities of the machine over 2*pi
        is_apera : bool
            True if an anti-periodicity is possible after the periodicities
        """

        p = self.get_pole_pair_number()

        # Get stator (anti)-periodicity in spatial domain
        pera_s, is_antipera_s = self.stator.comp_periodicity_spatial()

        # Get rotor (anti)-periodicities in spatial domain
        pera_r, is_antipera_r = self.rotor.comp_periodicity_spatial()

        # Get machine spatial periodicity
        pera = int(gcd(gcd(pera_s, pera_r), p))

        # Get machine time and spatial anti-periodicities
        is_apera = bool(is_antipera_s and is_antipera_r)

        return pera, is_apera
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
