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
