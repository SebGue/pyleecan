"""Electrical model of a PMSM from a look-up table on a grid of dq currents."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan._core.errors import FieldMissingError
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.electrical import Electrical
from pyleecan.output.lut_dq import LUTdq

if TYPE_CHECKING:
    from pyleecan.electrical.eec import EEC
    from pyleecan.machine.machine import Machine


class ElecLUTdq(Electrical):
    """Electrical model of a PMSM from a look-up table: the outputs of Electrical, with the parameters of the
    equivalent circuit (flux linkages, secant and incremental inductances) interpolated on the grid of the table at
    the operating point; the resistance is the one given, else computed (not in the table)

    The table is computed apart (``UseCaseLUTdq``).

    Attributes
    ----------
    LUT_enforced : LUTdq or None
        Look-up table of the machine on a grid of dq currents (UseCaseLUTdq)
        Default: None
    """

    LUT_enforced: LUTdq | None = None
    """Look-up table of the machine on a grid of dq currents (UseCaseLUTdq)"""

    def set_eec_parameters(self, eec: EEC, *, machine: Machine) -> None:
        """Set the parameters of the equivalent circuit at its operating point, interpolated in the look-up table

        Parameters
        ----------
        self : ElecLUTdq
            an ElecLUTdq object
        eec : EEC
            Equivalent circuit of the output (EEC_PMSM), at the operating point and temperatures of the model
        machine : Machine
            Machine of the simulation
        """
        if self.LUT_enforced is None:
            raise FieldMissingError(
                "ElecLUTdq.LUT_enforced is not set: compute the look-up table with UseCaseLUTdq and give it"
            )
        if not isinstance(eec, EEC_PMSM):
            raise ValueError(
                f"The equivalent circuit of ElecLUTdq is an EEC_PMSM, not {type(eec).__name__}"
            )
        eec.update_from_ref(self.LUT_enforced, machine=machine)
