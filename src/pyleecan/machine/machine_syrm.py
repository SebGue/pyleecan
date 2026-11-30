# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/MachineSyRM.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan.classes_common.errors import MSy_PError, MSy_WrongRotor, MSy_WrongStator
from pyleecan.Classes_pydantic.machine.lam_hole import LamHole
from pyleecan.Classes_pydantic.machine.lam_slot_wind import LamSlotWind
from pyleecan.Classes_pydantic.machine.machine_sync import MachineSync


class MachineSyRM(MachineSync):
    """Synchronous Reluctance Machine

    Attributes
    ----------
    rotor : LamHole or None
        Machine's Rotor
        Default: LamHole()
    stator : LamSlotWind or None
        Machine's Stator
        Default: LamSlotWind()
    """

    rotor: LamHole = Field(default_factory=lambda: LamHole())
    """Machine's Rotor"""
    stator: LamSlotWind = Field(default_factory=lambda: LamSlotWind())
    """Machine's Stator"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.MachineSyRM.check
    def check(self) -> None:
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
            raise MSy_WrongRotor("The Rotor of a MachineSyRM must be a LamHole")
        if not isinstance(self.stator, LamSlotWind):
            raise MSy_WrongStator("The Stator of a MachineSyRM must be a LamSlotWind")

        if self.rotor.get_pole_pair_number() != self.stator.get_pole_pair_number():
            raise MSy_PError("The stator and the rotor must have the same value for p")

    # Inlined from Methods.Machine.MachineSyRM.get_machine_type
    def get_machine_type(self) -> str:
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
