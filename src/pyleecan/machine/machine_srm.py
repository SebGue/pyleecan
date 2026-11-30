    # -*- coding: utf-8 -*-

    from ....Classes.LamSlot import LamSlot
    from ....Classes.LamSlotWind import LamSlotWind
    from ....Methods.Machine import MachineCheckError


    def check(self):
        """Check that the Machine object is correct

        Parameters
        ----------
        self : MachineSRM
            The machine object to check

        Returns
        -------
        None


        Raises
        _______
        SRM_WrongRotor
            The Rotor of a MachineSRM must be a LamSlot
        SRM_WrongStator
            The Stator of a MachineSRM must be a LamSlotWind

        """

        super(type(self), self).check()

        if not isinstance(self.rotor, LamSlot):
            raise SRM_WrongRotor("The Rotor of a MachineSRM must be a " "LamSlot")
        if not isinstance(self.stator, LamSlotWind):
            raise SRM_WrongStator("The Stator of a MachineSRM must be a " "LamSlotWind")


    class SRM_WrongRotor(MachineCheckError):
        pass


    class SRM_WrongStator(MachineCheckError):
        pass
    # -*- coding: utf-8 -*-


    def get_machine_type(self):
        """Return a string with the main information about the machine architecture

        Parameters
        ----------
        self : MachineSRM
            A MachineSRM object

        Returns
        -------
        type_str: str
            SRM Zs/Zr/p (int/ext rotor)

        """

        type_str = "SRM "
        if self.stator.slot is None:
            type_str += "0s / "
        elif self.stator.slot.Zs is not None:
            type_str += str(self.stator.slot.Zs) + "s / "
        else:
            type_str += "?s / "

        if self.rotor.slot is None:
            type_str += "0r / "
        elif self.rotor.slot.Zs is not None:
            type_str += str(self.rotor.slot.Zs) + "r / "
        else:
            type_str += "?r / "

        if self.stator.winding.qs is not None:
            type_str += str(self.stator.winding.qs) + "qs"
        else:
            type_str += "?qs"

        if self.stator.is_internal:
            type_str += " (ext rotor)"
        else:
            type_str += " (int rotor)"

        return type_str
