    # -*- coding: utf-8 -*-

    from ....Classes.LamSlotWind import LamSlotWind
    from ....Methods.Machine import MachineCheckError


    def check(self):
        """Check that the Machine object is correct

        Parameters
        ----------
        self : MachineWRSM
            A MachineWRSM object

        Returns
        -------
        None

        Raises
        _______
        M4C_WrongRotor
            The Rotor of a MachineWRSM must be a LamSlotWind
        M4C_WrongStator
            The Stator of a MachineWRSM must be a LamSlotWind
        M4C_PError
            The stator and the rotor winding must have the same value for p
        """

        super(type(self), self).check()

        if not isinstance(self.rotor, LamSlotWind):
            raise M4C_WrongRotor("The Rotor of a MachineWRSM must be a LamSlotWind")
        if not isinstance(self.stator, LamSlotWind):
            raise M4C_WrongStator("The Stator of a MachineWRSM must be a " "LamSlotWind")
        if self.rotor.winding.p != self.stator.winding.p:
            raise M4C_PError(
                "The stator and the rotor winding must have the " "same value for p"
            )


    class M4C_WrongRotor(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        with
            Winding

        """

        pass


    class M4C_WrongStator(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        with
            Winding

        """

        pass


    class M4C_PError(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        different
            p value

        """

        pass
    # -*- coding: utf-8 -*-


    def get_machine_type(self):
        """Return a string with the may information about the machine architecture

        Parameters
        ----------
        self : MachineWRSM
            A MachineWRSM object

        Returns
        -------
        type_str: str
            WRSM Zs/p (int/ext rotor)

        """

        type_str = "WRSM "

        if self.stator.slot.Zs is not None:
            type_str += str(self.stator.slot.Zs) + "s / "
        else:
            type_str += "?s / "

        if self.stator.winding.p is not None:
            type_str += str(self.stator.winding.p) + " p"
        else:
            type_str += "? p"

        if self.stator.is_internal:
            type_str += " (ext rotor)"
        else:
            type_str += " (int rotor)"

        return type_str
    # -*- coding: utf-8 -*-


    def is_synchronous(self):
        """Return if a machine is synchronous or not

        Parameters
        ----------
        self : MachineWRSM
            A MachineWRSM

        Returns
        -------
        is_synchronous: bool
            WRSM machines are synchronous

        """
        return True
