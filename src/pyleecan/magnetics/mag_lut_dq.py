"""Magnetic model of a PMSM from a look-up table on a grid of dq currents."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.errors import InputError
from pyleecan.magnetics.mag_lut import MagLUT
from pyleecan.output.lut_dq import LUTdq
from pyleecan.simulation.op_dq import OPdq

if TYPE_CHECKING:
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data import Data


class MagLUTdq(MagLUT):
    """Magnetic model of a PMSM from a look-up table on a grid of dq currents: the quantities of the table (air gap
    flux density, winding flux linkage, solutions of the mesh) interpolated linearly on the grid at the dq currents
    of each time step (PWM currents included), the torque computed from the flux density (Maxwell stress tensor)

    Constant currents at an operating point of the table: its outputs (``MagLUT``).

    Attributes
    ----------
    LUT_enforced : LUTdq or None
        Look-up table on a grid of dq currents with the outputs of its simulations (``UseCaseLUTdq``)
        Default: None
    """

    LUT_enforced: LUTdq | None = None  # ty: ignore[invalid-mutable-override]
    """Look-up table on a grid of dq currents with the outputs of its simulations (``UseCaseLUTdq``)"""

    def comp_weights(self, output: Output, *, Time: Data) -> dict[int, np.ndarray]:
        """Weights of the simulations of the table at the time steps of the simulation: bilinear on the grid at the
        dq currents of each time step (``LUTdq.get_interp_weights``); constant currents at an operating point of
        the table: its simulation

        Parameters
        ----------
        self : MagLUTdq
            a MagLUTdq object
        output : Output
            Output of the simulation (its stator currents)
        Time : Data
            Time axis of the simulation (its smallest period)

        Returns
        -------
        weights : dict
            Weights on the time steps (Nt,) by index of the simulation in the table
        """
        LUT = self.get_LUT()
        if not isinstance(LUT, LUTdq):
            raise InputError(
                f"MagLUTdq.LUT_enforced is a LUTdq, not {type(LUT).__name__}"
            )
        time = Time.get_values(is_smallestperiod=True)
        Is_dqh = output.elec.get_Is(Time=Time, is_dqh=True, output=output)
        Idq = np.asarray(
            Is_dqh.get_along(
                "time=axis_data", "phase", axis_data={"time": time}, is_squeeze=False
            )[Is_dqh.symbol]
        )
        Id, Iq = Idq[:, 0], Idq[:, 1]
        if np.allclose(Id, Id[0], atol=1e-6) and np.allclose(Iq, Iq[0], atol=1e-6):
            # Constant currents (no PWM): the simulation of the table at the same operating point
            index = LUT.get_index_OP(OPdq(Id_ref=float(Id[0]), Iq_ref=float(Iq[0])))
            if index is not None:
                return {index: np.ones(time.size)}
        return LUT.get_interp_weights(Id, Iq)
