from __future__ import annotations

from typing import Any

import numpy as np
from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.output.lut_dq import LUTdq
from pyleecan.output.lut_dq_grid import LUTdqGrid
from pyleecan.output.output import Output
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.var_load_current import VarLoadCurrent
from pyleecan.use_case.use_case import UseCase


class UseCaseLUT(UseCase):
    """Look-up table of a machine on a grid of dq currents: one simulation per (Id, Iq), the outputs kept (for
    MagLUT), reduced to a LUTdqGrid (flux linkages, inductances, torque); values: "grid" and the ``results``

    The input is an InputCurrent (its time and angle steps are the ones of the table); the operating points of the
    grid replace its operating point.

    Attributes
    ----------
    N0 : float
        Speed of the simulations
        Unit: rpm; Default: 1000
    Id : ndarray or None
        d-axis RMS currents of the grid
        Unit: Arms; Default: None
    Iq : ndarray or None
        q-axis RMS currents of the grid
        Unit: Arms; Default: None
    """

    N0: float = Field(default=1000, gt=0, json_schema_extra={"unit": "rpm"})
    """Speed of the simulations"""
    Id: NDArray | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """d-axis RMS currents of the grid"""
    Iq: NDArray | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """q-axis RMS currents of the grid"""

    def get_values(self, *, output: Output) -> dict[str, Any]:
        """The grid reduced from the table ("grid": LUTdqGrid) and the values asked (``results``)

        Parameters
        ----------
        self : UseCaseLUT
            a UseCaseLUT object
        output : Output
            Look-up table (LUTdq) with the outputs of its simulations

        Returns
        -------
        values : dict
            Values by name
        """
        if not isinstance(output, LUTdq):
            raise TypeError(
                f"The output of a UseCaseLUT is a LUTdq, not {type(output).__name__}"
            )
        grid = LUTdqGrid()
        grid.set_from_LUTdq(output)
        return {"grid": grid} | super().get_values(output=output)

    def run_simu(self, *, simu: Simu1) -> Output:
        """Run the simulations of the grid

        Parameters
        ----------
        self : UseCaseLUT
            a UseCaseLUT object
        simu : Simu1
            Simulation of the use case, its input an InputCurrent

        Returns
        -------
        LUT : LUTdq
            Look-up table with the outputs of its simulations
        """
        if not isinstance(simu.input, InputCurrent):
            raise TypeError(
                f"The input of a UseCaseLUT is an InputCurrent, not {type(simu.input).__name__}"
            )
        Id, Iq = np.meshgrid(
            needed(self.Id, "Id"), needed(self.Iq, "Iq"), indexing="ij"
        )
        OP = np.column_stack([np.full(Id.size, self.N0), Id.ravel(), Iq.ravel()])
        if simu.var_simu is None:
            simu.var_simu = VarLoadCurrent()
        if not isinstance(simu.var_simu, VarLoadCurrent):
            raise TypeError(
                f"The multi-simulation of a UseCaseLUT is a VarLoadCurrent, not {type(simu.var_simu).__name__}"
            )
        simu.var_simu.is_keep_all_output = True
        simu.var_simu.set_OP_array(
            OP, "N0", "Id", "Iq", is_update_input=True, input_index=0, simu=simu
        )
        LUT = LUTdq(simu=simu)
        LUT.simu.run(output=LUT)
        return LUT
