# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/MachineIPMSM.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan.classes_common.errors import M3C_PError, M3C_WrongRotor, M3C_WrongStator
from pyleecan.Classes_pydantic.machine.lam_h import LamH
from pyleecan.Classes_pydantic.machine.lam_hole import LamHole
from pyleecan.Classes_pydantic.machine.lam_slot_wind import LamSlotWind
from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.Classes_pydantic.machine.machine_sync import MachineSync


class MachineIPMSM(MachineSync):
    """Interior Permanent Magnet Synchronous Machine

    Attributes
    ----------
    rotor : LamH or None
        Machine's Rotor
        Default: LamH()
    stator : Lamination or None
        Machine's Stator
        Default: Lamination()
    """

    rotor: LamH = Field(default_factory=lambda: LamH())
    """Machine's Rotor"""
    stator: Lamination = Field(default_factory=lambda: Lamination())
    """Machine's Stator"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.MachineIPMSM.check
    def check(self) -> None:
        """Check that the Machine object is correct

        Parameters
        ----------
        self : MachineIPMSM
            A MachineIPMSM object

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
            raise M3C_WrongRotor("The Rotor of a Machine_Type_3 must be a LamHole")
        if not isinstance(self.stator, LamSlotWind):
            raise M3C_WrongStator(
                "The Stator of a Machine_Type_3 must be a LamSlotWind"
            )

        if self.rotor.get_pole_pair_number() != self.stator.get_pole_pair_number():
            raise M3C_PError("The stator and the rotor must have the same value for p")

    # Inlined from Methods.Machine.MachineIPMSM.get_machine_type
    def get_machine_type(self) -> str:
        """Return a string with the may information about the machine architecture

        Parameters
        ----------
        self : MachineIPMSM
            A MachineIPMSM object

        Returns
        -------
        type_str: str
            IPMSM Zs/Zr/p (int/ext rotor)

        """

        type_str = "IPMSM "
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
