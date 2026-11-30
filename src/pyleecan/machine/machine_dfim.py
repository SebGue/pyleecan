from __future__ import annotations

from pydantic import Field

from pyleecan._core.errors import M4C_PError, M4C_WrongRotor, M4C_WrongStator
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.machine_async import MachineAsync


class MachineDFIM(MachineAsync):
    """Doubly Fed Induction Machine

    Attributes
    ----------
    rotor : LamSlotWind or None
        Machine's Rotor
        Default: LamSlotWind()
    stator : LamSlotWind or None
        Machine's Stator
        Default: LamSlotWind()
    """

    rotor: LamSlotWind = Field(default_factory=lambda: LamSlotWind())
    """Machine's Rotor"""
    stator: LamSlotWind = Field(default_factory=lambda: LamSlotWind())
    """Machine's Stator"""

    # Inlined from Methods.Machine.MachineDFIM.check
    def check(self) -> None:
        """Check that the Machine object is correct

        Parameters
        ----------
        self : MachineDFIM
            A MachineDFIM object

        Returns
        -------
        None

        Raises
        _______
        M4C_WrongRotor
            The Rotor of a MachineDFIM must be a LamSlotWind
        M4C_WrongStator
            The Stator of a MachineDFIM must be a LamSlotWind
        M4C_PError
            The stator and the rotor winding must have the same value for p
        """

        super().check()

        if not isinstance(self.rotor, LamSlotWind):
            raise M4C_WrongRotor("The Rotor of a MachineDFIM must be a LamSlotWind")
        if not isinstance(self.stator, LamSlotWind):
            raise M4C_WrongStator("The Stator of a MachineDFIM must be a LamSlotWind")
        if self.rotor.needed_winding().p != self.stator.needed_winding().p:
            raise M4C_PError(
                "The stator and the rotor winding must have the same value for p"
            )

    # Inlined from Methods.Machine.MachineDFIM.get_machine_type
    def get_machine_type(self) -> str:
        """Return a string with the may information about the machine architecture

        Parameters
        ----------
        self : MachineDFIM
            A MachineDFIM object

        Returns
        -------
        type_str: str
            DFIM Zs/Zr/p (int/ext rotor)

        """

        type_str = "DFIM "

        if self.stator.needed_slot().Zs is not None:
            type_str += str(self.stator.needed_slot().Zs) + "s / "
        else:
            type_str += "?s / "

        if self.rotor.needed_slot().Zs is not None:
            type_str += str(self.rotor.needed_slot().Zs) + "r / "
        else:
            type_str += "?r / "

        if self.stator.needed_winding().p is not None:
            type_str += str(self.stator.needed_winding().p) + "p"
        else:
            type_str += "?p"

        if self.stator.is_internal:
            type_str += " (ext rotor)"
        else:
            type_str += " (int rotor)"

        return type_str
