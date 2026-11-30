# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/MachineSIPMSM.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan.classes_common.errors import (
    M2C_MagnetTooLarge,
    M2C_PError,
    M2C_WrongRotor,
    M2C_WrongStator,
)
from pyleecan.Classes_pydantic.machine.lam_slot_m import LamSlotM
from pyleecan.Classes_pydantic.machine.lam_slot_wind import LamSlotWind
from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.Classes_pydantic.machine.machine_sync import MachineSync


class MachineSIPMSM(MachineSync):
    """Inset and Surface Permanent Magnet Synchronous Machine

    Attributes
    ----------
    rotor : LamSlotM or None
        Machine's Rotor
        Default: LamSlotM()
    stator : Lamination or None
        Machine's Stator
        Default: Lamination()
    """

    rotor: LamSlotM = Field(default_factory=lambda: LamSlotM())
    """Machine's Rotor"""
    stator: Lamination = Field(default_factory=lambda: Lamination())
    """Machine's Stator"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.MachineSIPMSM.check
    def check(self) -> None:
        """Check that the Machine object is correct

        Parameters
        ----------
        self : MachineSIPMSM
            A MachineSIPMSM object

        Returns
        -------
        None

        Raises
        _______
        M2C_WrongRotor
            The Rotor of a Machine_Type_2 must be a LamSlotM
        M2C_WrongStator
            The Stator of a Machine_Type_2 must be a LamSlotWind
        M2C_PError
            The stator and the rotor must have the same value for p
        M2C_MagnetTooLarge
            The airgap is too small for the magnet
        """

        super(type(self), self).check()

        if not isinstance(self.rotor, LamSlotM):
            raise M2C_WrongRotor("The Rotor of a Machine_Type_2 must be a LamSlotM")
        if not isinstance(self.stator, LamSlotWind):
            raise M2C_WrongStator(
                "The Stator of a Machine_Type_2 must be a LamSlotWind"
            )

        if self.rotor.get_pole_pair_number() != self.stator.get_pole_pair_number():
            raise M2C_PError("The stator and the rotor must have the same value for p")

        if self.rotor.is_internal and (
            self.rotor.w_slot.comp_radius_mid_active(self.rotor.Rext)
            + self.rotor.Hscr / 2.0
            > self.stator.Rint
        ):
            raise M2C_MagnetTooLarge("The airgap is too small for the magnet")

    # Inlined from Methods.Machine.MachineSIPMSM.get_machine_type
    def get_machine_type(self):
        """Return a string with the may information about the machine architecture

        Parameters
        ----------
        self : MachineSIPMSM
            A MachineSIPMSM object

        Returns
        -------
        str
            type_str: SIPMSM Zs/p (int/ext rotor)

        """

        type_str = "SIPMSM "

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
