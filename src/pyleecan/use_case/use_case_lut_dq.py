"""Look-up table of a machine on a grid of dq currents, as a use case."""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
from pydantic import Field

from pyleecan._core.pyleecan_model import NDArray
from pyleecan.loss.loss import Loss
from pyleecan.magnetics.mag_elmer import MagElmer
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.output.lut_dq import LUTdq
from pyleecan.output.output import Output
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.var_load_current import VarLoadCurrent
from pyleecan.use_case.use_case import UseCase

MagneticModel = Literal["MagFEMM", "MagElmer"]
"""Names of the magnetic models of a look-up table"""


def _default_magnetic_models() -> list[MagneticModel]:
    """MagFEMM only"""
    return ["MagFEMM"]


class UseCaseLUTdq(UseCase):
    """Look-up table of a machine on a grid of dq currents: one magnetic simulation per (Id, Iq) (InputCurrent,
    VarLoadCurrent), the outputs kept (for MagLUT), and its grid (flux linkages, inductances, torque), given to
    ``ElecLUTdq.LUT_enforced``; values: "grid" (the table reduced to its grid) and the ``results``

    The currents of each axis are given by their values (``Id``) or by their bounds and number (``Id_min``,
    ``Id_max``, ``n_Id``). Several magnetic models (``magnetic_models``) or machines: a table for each, compared.

    Attributes
    ----------
    N0 : float
        Speed of the simulations
        Unit: rpm; Default: 1000
    Id : ndarray or None
        d-axis RMS currents of the grid; None: given by Id_min, Id_max and n_Id
        Unit: Arms; Default: None
    Id_min : float or None
        Minimum d-axis RMS current of the grid (with Id_max and n_Id)
        Unit: Arms; Default: None
    Id_max : float or None
        Maximum d-axis RMS current of the grid
        Unit: Arms; Default: None
    n_Id : int or None
        Number of d-axis currents of the grid, from Id_min to Id_max
        Default: None; Minimum: 1
    Iq : ndarray or None
        q-axis RMS currents of the grid; None: given by Iq_min, Iq_max and n_Iq
        Unit: Arms; Default: None
    Iq_min : float or None
        Minimum q-axis RMS current of the grid (with Iq_max and n_Iq)
        Unit: Arms; Default: None
    Iq_max : float or None
        Maximum q-axis RMS current of the grid
        Unit: Arms; Default: None
    n_Iq : int or None
        Number of q-axis currents of the grid, from Iq_min to Iq_max
        Default: None; Minimum: 1
    Nt_tot : int
        Number of time steps of each simulation
        Default: 120; Minimum: 1
    Na_tot : int
        Number of angular steps of each simulation
        Default: 2048; Minimum: 1
    is_periodicity_t : bool
        True to use the time periodicity of the machine
        Default: True
    is_periodicity_a : bool
        True to use the angular periodicity of the machine
        Default: True
    magnetic_models : list
        Magnetic models ("MagFEMM", "MagElmer"); several: a table for each, compared
        Default: ["MagFEMM"]
    Kmesh_fineness : float
        Fineness of the mesh of the magnetic models (1: default mesh)
        Default: 1
    nb_worker : int
        Number of processes of the magnetic models
        Default: 1; Minimum: 1
    is_get_meshsolution : bool
        True to keep the magnetic fields on the mesh of each simulation (needed by the loss models on the mesh)
        Default: False
    loss : Loss or None
        Loss model computed at each operating point of the grid (efficiency maps: ElecLUTdq interpolates the
        losses); None: no losses
        Default: None
    """

    N0: float = Field(default=1000, gt=0, json_schema_extra={"unit": "rpm"})
    """Speed of the simulations"""
    Id: NDArray | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """d-axis RMS currents of the grid; None: given by Id_min, Id_max and n_Id"""
    Id_min: float | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """Minimum d-axis RMS current of the grid (with Id_max and n_Id)"""
    Id_max: float | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """Maximum d-axis RMS current of the grid"""
    n_Id: int | None = Field(default=None, ge=1)
    """Number of d-axis currents of the grid, from Id_min to Id_max"""
    Iq: NDArray | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """q-axis RMS currents of the grid; None: given by Iq_min, Iq_max and n_Iq"""
    Iq_min: float | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """Minimum q-axis RMS current of the grid (with Iq_max and n_Iq)"""
    Iq_max: float | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """Maximum q-axis RMS current of the grid"""
    n_Iq: int | None = Field(default=None, ge=1)
    """Number of q-axis currents of the grid, from Iq_min to Iq_max"""
    Nt_tot: int = Field(default=120, ge=1)
    """Number of time steps of each simulation"""
    Na_tot: int = Field(default=2048, ge=1)
    """Number of angular steps of each simulation"""
    is_periodicity_t: bool = True
    """True to use the time periodicity of the machine"""
    is_periodicity_a: bool = True
    """True to use the angular periodicity of the machine"""
    magnetic_models: list[MagneticModel] = Field(
        default_factory=_default_magnetic_models, min_length=1
    )
    """Magnetic models ("MagFEMM", "MagElmer"); several: a table for each, compared"""
    Kmesh_fineness: float = 1
    """Fineness of the mesh of the magnetic models (1: default mesh)"""
    nb_worker: int = Field(default=1, ge=1)
    """Number of processes of the magnetic models"""
    is_get_meshsolution: bool = False
    """True to keep the magnetic fields on the mesh of each simulation (needed by the loss models on the mesh)"""
    loss: Loss | None = None
    """Loss model computed at each operating point of the grid (efficiency maps: ElecLUTdq interpolates the
    losses); None: no losses"""

    def convert_output(self, output: Output) -> LUTdq:
        """The look-up table of the simulations of a variant, with its grid

        Parameters
        ----------
        self : UseCaseLUTdq
            a UseCaseLUTdq object
        output : Output
            Output of the simulations of the grid (XOutput)

        Returns
        -------
        LUT : LUTdq
            Look-up table with the outputs of its simulations and its grid
        """
        LUT = output if isinstance(output, LUTdq) else LUTdq.from_object(output)
        LUT.comp_grid()
        return LUT

    def get_axes(self) -> dict[str, dict[str, dict[str, Any]]]:
        """Comparison axes: the machines, the magnetic models (several), the axes of ``axes``

        Parameters
        ----------
        self : UseCaseLUTdq
            a UseCaseLUTdq object

        Returns
        -------
        axes : dict
            By axis name, the changes of the simulation by variant label
        """
        axes = super().get_axes()
        if len(self.magnetic_models) > 1:
            if len(set(self.magnetic_models)) < len(self.magnetic_models):
                raise ValueError(
                    f"{self.name}: a magnetic model given twice in {self.magnetic_models}"
                )
            axes["magnetics"] = {
                name: {"mag": self.get_magnetics(name)} for name in self.magnetic_models
            }
        return axes

    def get_currents(self) -> tuple[np.ndarray, np.ndarray]:
        """RMS currents of the grid, along d and q: the values given, or their bounds and number

        Parameters
        ----------
        self : UseCaseLUTdq
            a UseCaseLUTdq object

        Returns
        -------
        Id : ndarray
            d-axis RMS currents [Arms]
        Iq : ndarray
            q-axis RMS currents [Arms]
        """
        return (
            _currents("d", self.Id, self.Id_min, self.Id_max, self.n_Id),
            _currents("q", self.Iq, self.Iq_min, self.Iq_max, self.n_Iq),
        )

    def get_magnetics(self, name: MagneticModel) -> MagFEMM | MagElmer:
        """Magnetic model of the table, with the settings of the use case

        Parameters
        ----------
        self : UseCaseLUTdq
            a UseCaseLUTdq object
        name : str
            "MagFEMM" or "MagElmer"

        Returns
        -------
        mag : MagFEMM or MagElmer
            Magnetic model
        """
        model = {"MagFEMM": MagFEMM, "MagElmer": MagElmer}[name]
        return model(
            is_periodicity_t=self.is_periodicity_t,
            is_periodicity_a=self.is_periodicity_a,
            Kmesh_fineness=self.Kmesh_fineness,
            nb_worker=self.nb_worker,
            is_get_meshsolution=self.is_get_meshsolution,
        )

    def get_simu(self) -> Simu1:
        """Simulation of the grid: the currents of the grid at N0 (VarLoadCurrent, all outputs kept), the first
        magnetic model, the loss model

        Parameters
        ----------
        self : UseCaseLUTdq
            a UseCaseLUTdq object

        Returns
        -------
        simu : Simu1
            Simulation of the table
        """
        Id, Iq = np.meshgrid(*self.get_currents(), indexing="ij")
        OP = np.column_stack([np.full(Id.size, self.N0), Id.ravel(), Iq.ravel()])
        simu = super().get_simu()
        simu.input = InputCurrent(
            OP=OPdq(N0=self.N0),
            Nt_tot=self.Nt_tot,
            Na_tot=self.Na_tot,
        )
        simu.mag = self.get_magnetics(self.magnetic_models[0])
        if self.loss is not None:
            simu.loss = self.loss.model_copy(deep=True)
        simu.var_simu = VarLoadCurrent(is_keep_all_output=True)
        simu.var_simu.set_OP_array(
            OP, "N0", "Id", "Iq", is_update_input=True, input_index=0, simu=simu
        )
        return simu

    def get_values(self, *, output: Output) -> dict[str, Any]:
        """The table reduced to its grid ("grid": LUTdq without the outputs of its simulations; by variant when
        there are several) and the values asked (``results``)

        Parameters
        ----------
        self : UseCaseLUTdq
            a UseCaseLUTdq object
        output : Output
            Look-up table (LUTdq) with the outputs of its simulations; several variants: an XOutput of them

        Returns
        -------
        values : dict
            Values by name
        """

        def grid(LUT: Output) -> LUTdq:
            if not isinstance(LUT, LUTdq):
                raise TypeError(
                    f"The output of a UseCaseLUTdq is a LUTdq, not {type(LUT).__name__}"
                )
            return LUT.get_grid()

        return {"grid": self.map_variants(output, grid)} | super().get_values(
            output=output
        )


def _currents(
    axis: str,
    values: np.ndarray | None,
    minimum: float | None,
    maximum: float | None,
    number: int | None,
) -> np.ndarray:
    """Currents of an axis of the grid: the values given, or their bounds and number (one or the other)"""
    bounds = (minimum, maximum, number)
    if values is not None:
        if any(value is not None for value in bounds):
            raise ValueError(
                f"I{axis} and I{axis}_min, I{axis}_max, n_I{axis} are given: give one or the other"
            )
        return np.asarray(values, dtype=float)
    if minimum is None or maximum is None or number is None:
        raise ValueError(
            f"The currents of the {axis}-axis are not set: give I{axis}, or I{axis}_min, I{axis}_max and n_I{axis}"
        )
    return np.linspace(minimum, maximum, number)
