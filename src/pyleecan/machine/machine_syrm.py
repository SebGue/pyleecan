    # -*- coding: utf-8 -*-

    from ....Classes.LamHole import LamHole
    from ....Classes.LamSlotWind import LamSlotWind
    from ....Methods.Machine import MachineCheckError


    def check(self):
        """Check that the Machine object is correct

        Parameters
        ----------
        self : MachineSyRM
            The machine object to check

        Returns
        -------
        None


        Raises
        _______
        M3C_WrongRotor
            The Rotor of a Machine_Type_3 must be a LamHole
        M3C_WrongStator
            The Stator of a Machine_Type_3 must be a LamSlotWind
        M3C_PError
            The stator and the rotor must have the same value for p

        """

        super(type(self), self).check()

        if not isinstance(self.rotor, LamHole):
            raise MSy_WrongRotor("The Rotor of a MachineSyRM must be a " "LamHole")
        if not isinstance(self.stator, LamSlotWind):
            raise MSy_WrongStator("The Stator of a MachineSyRM must be a " "LamSlotWind")

        if self.rotor.get_pole_pair_number() != self.stator.get_pole_pair_number():
            raise MSy_PError("The stator and the rotor must have the same " "value for p")


    class MSy_WrongRotor(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        with
            Magnet

        """

        pass


    class MSy_WrongStator(MachineCheckError):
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


    class MSy_PError(MachineCheckError):
        """

        Parameters
        ----------

        Returns
        -------

        Raises
        ------
        values


        """

        pass
    # -*- coding: utf-8 -*-


    def get_machine_type(self):
        """Return a string with the may information about the machine architecture

        Parameters
        ----------
        self : MachineSyRM
            A MachineSyRM object

        Returns
        -------
        type_str: str
            SyRM Zs/Zr/p (int/ext rotor)

        """

        type_str = "SyRM "
        if self.stator.slot.Zs is not None:
            type_str += str(self.stator.slot.Zs) + "s / "
        else:
            type_str += "?s / "

        if self.stator.winding.p is not None:
            type_str += str(self.stator.winding.p) + "p"
        else:
            type_str += "?p"

        if self.stator.is_internal:
            type_str += " (ext rotor)"
        else:
            type_str += " (int rotor)"

        return type_str
