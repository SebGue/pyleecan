from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import numpy as np

from pyleecan._core.errors import InputError
from pyleecan._core.logger_context import get_logger
from pyleecan.magnetics.magnetics import Magnetics
from pyleecan.mesh.solution_data import SolutionData
from pyleecan.mesh.solution_vector import SolutionVector
from pyleecan.output.lut import LUT
from pyleecan.scidatatool.vector_field import VectorField

if TYPE_CHECKING:
    from pyleecan.mesh.mesh_solution import MeshSolution
    from pyleecan.output.out_mag import OutMag
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data import Data
    from pyleecan.scidatatool.data_nd import DataND


class MagLUT(Magnetics):
    """Magnetic model reading its results in a look-up table: the outputs of the simulation of the same (Id, Iq),
    on the time axis of the simulation

    Attributes
    ----------
    LUT_enforced : LUT or None
        Look-up table with the outputs of its simulations (computed with ``is_keep_all_output=True``)
        Default: None
    """

    MESH_QUANTITIES: ClassVar[tuple[str, ...]] = ("B", "A_z^{element}")
    """Solutions of the mesh kept with ``type_meshsolution=1`` (loss calculation)"""

    LUT_enforced: LUT | None = None
    """Look-up table with the outputs of its simulations (computed with ``is_keep_all_output=True``)"""

    def _meshsolution(
        self, meshsolution: MeshSolution, axes_dict: dict[str, Data]
    ) -> MeshSolution:
        """Copy of the mesh solution of the table on the time axes of the simulation (stator frame: "_S",
        rotor frame: "_R"); the solutions for the losses only with ``type_meshsolution=1``"""
        result = meshsolution.model_copy(deep=True)
        for key in list(result.solution_dict):
            frame = key[-2:] if key[-2:] in ("_S", "_R") else ""
            if (
                self.type_meshsolution == 1
                and key.removesuffix(frame) not in self.MESH_QUANTITIES
            ):
                del result.solution_dict[key]
                continue
            time = axes_dict.get("time" + frame, axes_dict["time"])
            solution = result.solution_dict[key]
            if (
                isinstance(solution, (SolutionVector, SolutionData))
                and solution.field is not None
            ):
                solution.field = _on_time(solution.field, time)
        return result

    def get_outmag(self, output: Output) -> OutMag:
        """Magnetic output of the look-up table at the operating point of an output

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation (its operating point: ``output.elec.OP``)

        Returns
        -------
        outmag : OutMag
            Magnetic output of the simulation of the table at the same (Id, Iq)
        """
        LUT = self.LUT_enforced
        if LUT is None:
            raise InputError("MagLUT.LUT_enforced is not set: give the look-up table")
        if output.elec.OP is None:
            raise InputError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        Idq = output.elec.OP.get_Id_Iq()
        for out in LUT.output_list:
            if out is None or out.elec.OP is None:
                continue
            Idq_ii = out.elec.OP.get_Id_Iq()
            if np.isclose(Idq["Id"], Idq_ii["Id"]) and np.isclose(
                Idq["Iq"], Idq_ii["Iq"]
            ):
                return out.mag
        raise InputError(
            f"The operating point (Id, Iq) = ({Idq['Id']}, {Idq['Iq']}) is not in the look-up table"
            " (its outputs are kept with is_keep_all_output=True)"
        )

    def run(self, *, output: Output) -> None:
        """Set the magnetic output from the one of the look-up table at the same (Id, Iq)

        The time axes are the ones of the simulation (its speed can differ from the one of the table); the
        table must have the same number of time steps and periodicities.

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation
        """
        get_logger(self).info("Starting Magnetic module")
        get_logger(self).debug("Using " + type(self).__name__ + " object")

        output.mag.Slice = self.get_slice_model(simu=output.simu)
        axes_dict = self.comp_axes(output)
        outmag_lut = self.get_outmag(output)

        mag = output.mag
        mag.Tem_av = outmag_lut.Tem_av
        mag.Tem_rip_pp = outmag_lut.Tem_rip_pp
        mag.Tem_rip_norm = outmag_lut.Tem_rip_norm
        mag.Rag = outmag_lut.Rag

        time, time_Tem = axes_dict["time"], axes_dict["time_Tem"]
        if outmag_lut.B is not None:
            mag.B = _on_time(outmag_lut.B, time)
        if outmag_lut.Phi_wind_stator is not None:
            mag.Phi_wind_stator = _on_time(outmag_lut.Phi_wind_stator, time)
        if outmag_lut.Phi_wind is not None:
            mag.Phi_wind = {
                key: _on_time(value, time) for key, value in outmag_lut.Phi_wind.items()
            }
        if outmag_lut.Tem is not None:
            mag.Tem = _on_time(outmag_lut.Tem, time_Tem)
        if outmag_lut.Tem_slice is not None:
            mag.Tem_slice = _on_time(outmag_lut.Tem_slice, time_Tem)
        if outmag_lut.meshsolution is not None:
            mag.meshsolution = self._meshsolution(outmag_lut.meshsolution, axes_dict)

        # Axes of the elements and nodes of the mesh
        for key, axis in (outmag_lut.axes_dict or {}).items():
            if "indice" in key:
                axes_dict[key] = axis.model_copy(deep=True)
        mag.axes_dict = axes_dict
        mag.comp_power(output=output)


def _on_time(data, time: Data):
    """Copy of a DataND (or of the components of a VectorField) with its time axis replaced"""
    if isinstance(data, VectorField):
        result = data.model_copy(deep=True)
        result.components = {
            key: _on_time(comp, time) for key, comp in data.components.items()
        }
        return result
    result: DataND = data.model_copy(deep=True)
    result.axes = [
        time.model_copy(deep=True) if axis.name == "time" else axis
        for axis in result.axes
    ]
    return result
