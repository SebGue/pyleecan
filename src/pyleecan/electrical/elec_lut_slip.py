"""Electrical model of a SCIM from a look-up table."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan._core.errors import FieldMissingError
from pyleecan.electrical.eec_scim import EEC_SCIM
from pyleecan.electrical.electrical import Electrical
from pyleecan.output.lut_slip import LUTslip

if TYPE_CHECKING:
    from pyleecan.electrical.eec import EEC
    from pyleecan.machine.machine import Machine


class ElecLUTslip(Electrical):
    """Electrical model of a SCIM from a look-up table: the outputs of Electrical, with the parameters of the
    equivalent circuit taken from the table (magnetizing inductance function of the current, leakage inductances,
    skin effect; the resistances at the temperatures of the model)

    Attributes
    ----------
    LUT_enforced : LUTslip or None
        Look-up table of the machine (its equivalent circuit with the magnetizing tables Lm_table, Im_table)
        Default: None
    """

    LUT_enforced: LUTslip | None = None
    """Look-up table of the machine (its equivalent circuit with the magnetizing tables Lm_table, Im_table)"""

    def set_eec_parameters(self, eec: EEC, *, machine: Machine) -> None:
        """Set the parameters of the equivalent circuit at its operating point from the look-up table

        Parameters
        ----------
        self : ElecLUTslip
            an ElecLUTslip object
        eec : EEC
            Equivalent circuit of the output (EEC_SCIM), at the operating point and temperatures of the model
        machine : Machine
            Machine of the simulation
        """
        if self.LUT_enforced is None:
            raise FieldMissingError(
                "ElecLUTslip.LUT_enforced is not set: give the look-up table of the machine"
            )
        if not isinstance(eec, EEC_SCIM):
            raise ValueError(
                f"The equivalent circuit of ElecLUTslip is an EEC_SCIM, not {type(eec).__name__}"
            )
        eec.clear_parameters()  # Parameters of the table
        # Skin effect of the equivalent circuit of the table
        eec_ref = self.LUT_enforced.get_eec()
        if eec_ref is not None:
            eec.type_skin_effect = eec_ref.type_skin_effect
        eec.update_from_ref(self.LUT_enforced, machine=machine)
