"""Magnetic model reading its results in a look-up table."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal

import numpy as np

from pyleecan._core.errors import InputError
from pyleecan._core.logger_context import get_logger
from pyleecan.magnetics.magnetics import Magnetics
from pyleecan.mesh.solution_data import SolutionData
from pyleecan.mesh.solution_vector import SolutionVector
from pyleecan.output.lut import LUT
from pyleecan.output.out_loss_model import OutLossModel
from pyleecan.scidatatool.vector_field import VectorField

if TYPE_CHECKING:
    from pyleecan.mesh.mesh_solution import MeshSolution
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data import Data
    from pyleecan.scidatatool.data_nd import DataND


class MagLUT(Magnetics):
    """Magnetic model reading its results in a look-up table: the outputs of the simulation of the table at the
    same operating point, on the time and angle axes of the simulation

    The quantities of the table (air gap flux density, winding flux linkage, solutions of the mesh) are taken at the
    same electrical angles (``angle_elec`` normalization of the time axes: the speed can differ from the one of the
    table), on the smallest periods of the axes of the simulation, interpolated linearly when the discretization
    differs. The torque is computed from the air gap flux density (Maxwell stress tensor, ``OutMag.store``):
    ``type_torque="MST"`` only.

    Attributes
    ----------
    LUT_enforced : LUT or None
        Look-up table with the outputs of its simulations (computed with ``is_keep_all_output=True``)
        Default: None
    type_loss_interp : {"mesh", "coeff"}
        Losses of ``loss_dict``: "mesh" computed by its loss models on the mesh solution of the table interpolated (the most accurate), "coeff" the coefficients of the losses of the table (``OutLoss.loss_dict``, computed with the table) interpolated with the same weights
        Default: "mesh"
    """

    LUT_enforced: LUT | None = None
    """Look-up table with the outputs of its simulations (computed with ``is_keep_all_output=True``)"""
    type_loss_interp: Literal["mesh", "coeff"] = "mesh"
    """Losses of ``loss_dict``: "mesh" computed by its loss models on the mesh solution of the table interpolated (the most accurate), "coeff" the coefficients of the losses of the table (``OutLoss.loss_dict``, computed with the table) interpolated with the same weights"""

    def _interp_meshsolution(
        self,
        output: Output,
        meshsolution: MeshSolution,
        *,
        axes_dict: dict[str, Data],
        ratio: float,
        weights: dict[int, np.ndarray],
    ) -> MeshSolution:
        """Mesh solution of the table weighted on the time axes of the simulation (stator frame: "_S", rotor
        frame: "_R": their weights computed on their axes); all the solutions of the table (the ``solution_list`` of
        the magnetic model which computed it)"""
        LUT = self.get_LUT()
        result = meshsolution.model_copy(deep=True)
        weights_frame = {"": weights}
        for key in list(result.solution_dict):
            frame = key[-2:] if key[-2:] in ("_S", "_R") else ""
            solution = result.solution_dict[key]
            if not isinstance(solution, (SolutionVector, SolutionData)):
                raise ValueError(
                    f"The solution {key} of the mesh of the look-up table is not a SolutionData or a SolutionVector:"
                    " it cannot be interpolated"
                )
            Time = axes_dict.get("time" + frame, axes_dict["time"])
            if frame not in weights_frame:
                weights_frame[frame] = self.comp_weights(output, Time=Time)
            time = Time.get_values(is_smallestperiod=True) * ratio
            fields = []
            for index in weights_frame[frame]:
                mesh = LUT.get_output(index).mag.meshsolution
                if mesh is None or key not in mesh.solution_dict:
                    raise InputError(
                        f"The simulation {index} of the look-up table has no solution {key} of the mesh"
                    )
                fields.append(mesh.solution_dict[key].field)
            solution.field = _weighted_field(
                fields, list(weights_frame[frame].values()), time=time, Time=Time
            )
        return result

    def _is_mesh_needed(self) -> bool:
        """True if the mesh solution is interpolated: asked (``is_get_meshsolution``) or needed by the losses
        (``type_loss_interp="mesh"``)"""
        return self.is_get_meshsolution or (
            bool(self.loss_dict) and self.type_loss_interp == "mesh"
        )

    def comp_losses(self, *, output: Output) -> None:
        """Compute the losses of ``loss_dict``, stored in ``output.loss.loss_dict``: on the mesh solution
        interpolated (``comp_losses_interp_mesh``) or from the coefficients of the table
        (``comp_losses_interp_coeff``), by ``type_loss_interp``

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation
        """
        if self.type_loss_interp == "mesh":
            self.comp_losses_interp_mesh(output=output)
        else:
            self.comp_losses_interp_coeff(output=output)

    def comp_losses_interp_coeff(self, *, output: Output) -> None:
        """Losses of ``loss_dict`` from the ones of the simulations of the table (``OutLoss.loss_dict``): their
        coefficients (polynomial in the electrical frequency) weighted as the other quantities (``comp_weights``,
        mean over the time steps); the losses of the table computed by the models of its simulations

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation (its operating point, the magnetic axes)
        """
        if not self.loss_dict:
            return
        LUT = self.get_LUT()
        OP = output.elec.OP
        axes_dict = output.mag.axes_dict
        if OP is None or axes_dict is None:
            raise InputError(
                "The losses of the table are interpolated after the magnetic model (OutElec.OP, OutMag.axes_dict)"
            )
        weights = {
            index: float(np.mean(weight))
            for index, weight in self.comp_weights(
                output, Time=axes_dict["time"]
            ).items()
        }
        felec = OP.get_felec()
        for name in self.loss_dict:
            coeff_dict: dict[str, float] = {}
            table = None
            for index, weight in weights.items():
                table = LUT.get_output(index).loss.loss_dict.get(name)
                if table is None or table.coeff_dict is None:
                    raise InputError(
                        f"The simulation {index} of the look-up table has no {name} losses: compute the table with"
                        " them (loss_dict of its magnetic model)"
                    )
                for key, value in table.coeff_dict.items():
                    coeff_dict[key] = coeff_dict.get(key, 0) + weight * value
            assert table is not None  # At least one simulation of the table
            out_loss = OutLossModel(
                name=name,
                coeff_dict=coeff_dict,
                group=table.group,
                loss_model=table.loss_model,
            )
            out_loss.get_loss_scalar(felec)  # scalar_value
            output.loss.loss_dict[name] = out_loss

    def comp_losses_interp_mesh(self, *, output: Output) -> None:
        """Losses of ``loss_dict`` computed by its loss models on the mesh solution of the table interpolated
        (``Magnetics.comp_losses``; the mesh solution interpolated even without ``is_get_meshsolution``, removed
        then)

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation
        """
        super().comp_losses(output=output)

    def comp_weights(self, output: Output, *, Time: Data) -> dict[int, np.ndarray]:
        """Weights of the simulations of the table at the time steps of the simulation: the simulation of the table
        at the operating point of the output (``LUT.get_index_OP``)

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation (its operating point: ``output.elec.OP``)
        Time : Data
            Time axis of the simulation (its smallest period)

        Returns
        -------
        weights : dict
            Weights on the time steps (Nt,) by index of the simulation in the table
        """
        LUT = self.get_LUT()
        OP = output.elec.OP
        if OP is None:
            raise InputError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        index = LUT.get_index_OP(OP)
        if index is None:
            raise InputError(
                f"The operating point {OP.get_OP_array('Id', 'Iq')[0].tolist()} (Id, Iq) is not in the look-up"
                " table: interpolate it with MagLUTdq"
            )
        return {index: np.ones(Time.get_length(is_smallestperiod=True))}

    def get_LUT(self) -> LUT:
        """Look-up table of the model, with the outputs of its simulations

        Parameters
        ----------
        self : MagLUT
            a MagLUT object

        Returns
        -------
        LUT : LUT
            Look-up table of the model
        """
        LUT = self.LUT_enforced
        if LUT is None:
            raise InputError(
                f"{type(self).__name__}.LUT_enforced is not set: give the look-up table"
            )
        if len(LUT.output_list) == 0:
            raise InputError(
                "The look-up table has no outputs of its simulations: compute it keeping them"
                " (is_keep_all_output=True)"
            )
        return LUT

    def interp_outputs(self, output: Output, *, axes_dict: dict[str, Data]) -> dict:
        """Magnetic quantities of the simulation from the ones of the table, weighted (``comp_weights``)

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation
        axes_dict : dict
            Axes of the simulation (``comp_axes``)

        Returns
        -------
        out_dict : dict
            Quantities for ``OutMag.store``: air gap flux density "B_{rad}", "B_{circ}", "B_{ax}" (Nt, Na, Nz),
            winding flux linkage "Phi_wind" by lamination (Nt, qs, Nz), "Rag", "meshsolution" with
            ``is_get_meshsolution``
        """
        LUT = self.get_LUT()
        Time, Angle = axes_dict["time"], axes_dict["angle"]
        weights = self.comp_weights(output, Time=Time)
        outmags = {index: LUT.get_output(index).mag for index in weights}
        outmag_ref = next(iter(outmags.values()))
        if outmag_ref.axes_dict is None:
            raise ValueError(
                "The outputs of the look-up table have no axes (OutMag.axes_dict)"
            )
        ratio = _time_ratio(Time, outmag_ref.axes_dict["time"])
        time = Time.get_values(is_smallestperiod=True) * ratio
        angle = Angle.get_values(is_smallestperiod=True)

        out_dict: dict = {"Rag": outmag_ref.Rag}
        for component, key in (
            ("radial", "B_{rad}"),
            ("tangential", "B_{circ}"),
            ("axial", "B_{ax}"),
        ):
            if outmag_ref.B is not None and component in outmag_ref.B.components:
                out_dict[key] = _weighted_sum(
                    [mag.B.components[component] for mag in outmags.values()],  # ty: ignore[unresolved-attribute]
                    list(weights.values()),
                    time=time,
                    angle=angle,
                )
        if outmag_ref.Phi_wind_slice is not None:
            out_dict["Phi_wind"] = {
                label: _weighted_sum(
                    [mag.Phi_wind_slice[label] for mag in outmags.values()],  # ty: ignore[not-subscriptable]
                    list(weights.values()),
                    time=time,
                )
                for label in outmag_ref.Phi_wind_slice
            }
        if self._is_mesh_needed():
            if outmag_ref.meshsolution is None:
                raise InputError(
                    "The look-up table has no mesh solution: compute it with is_get_meshsolution=True"
                )
            out_dict["meshsolution"] = self._interp_meshsolution(
                output,
                outmag_ref.meshsolution,
                axes_dict=axes_dict,
                ratio=ratio,
                weights=weights,
            )
            # Axes of the elements and nodes of the mesh
            for key, axis in outmag_ref.axes_dict.items():
                if "indice" in key:
                    axes_dict[key] = axis.model_copy(deep=True)
        return out_dict

    def run(self, *, output: Output) -> None:
        """Set the magnetic output from the outputs of the look-up table (``interp_outputs``), the torque and power
        computed from them (``OutMag.store``)

        Parameters
        ----------
        self : MagLUT
            a MagLUT object
        output : Output
            Output of the simulation
        """
        get_logger(self).info("Starting Magnetic module")
        get_logger(self).debug("Using " + type(self).__name__ + " object")
        if self.type_torque != "MST":
            raise InputError(
                f'{type(self).__name__} computes the torque from the air gap flux density: type_torque="MST"'
            )

        output.mag.Slice = self.get_slice_model(simu=output.simu)
        axes_dict = self.comp_axes(output)
        if self._is_mesh_needed() and self.is_periodicity_t and "time_S" in axes_dict:
            # Quantities of the air gap in the stator frame (as Magnetics.run)
            axes_dict["time"] = axes_dict["time_S"].model_copy(deep=True)
        out_dict = self.interp_outputs(output, axes_dict=axes_dict)
        output.mag.Rag = out_dict[
            "Rag"
        ]  # Radius of the torque by Maxwell stress tensor
        output.mag.store(out_dict, axes_dict, output=output)
        output.mag.comp_power(output=output)


def _interp_periodic(
    values: np.ndarray, axis_values: np.ndarray, new_values: np.ndarray, index: int
) -> np.ndarray:
    """Values along an axis sampled uniformly on one period, interpolated linearly at new values of the axis (taken
    modulo the period); no interpolation at the values of the axis"""
    N = axis_values.size
    if N == 1:
        return np.take(values, np.zeros(new_values.size, dtype=int), axis=index)
    step = axis_values[1] - axis_values[0]
    if not np.allclose(np.diff(axis_values), step):
        raise ValueError(
            "The axis of the look-up table is not uniform: it cannot be interpolated periodically"
        )
    position = (new_values - axis_values[0]) / step
    rounded = np.round(position)
    position = np.where(np.isclose(position, rounded, atol=1e-6), rounded, position)
    i0 = np.floor(position).astype(int)
    fraction = position - i0
    i0 = np.mod(i0, N)
    if np.all(fraction == 0):
        if i0.size == N and np.all(i0 == np.arange(N)):
            return values  # Same axis
        return np.take(values, i0, axis=index)
    shape = [1] * values.ndim
    shape[index] = -1
    v0 = np.take(values, i0, axis=index)
    v1 = np.take(values, np.mod(i0 + 1, N), axis=index)
    return v0 + fraction.reshape(shape) * (v1 - v0)


def _interp_values(
    data: DataND, *, time: np.ndarray, angle: np.ndarray | None = None
) -> np.ndarray:
    """Values of a quantity of the table at times (and angles) of the table: its time and angle axes on one period,
    interpolated periodically; the other axes as stored (smallest period)"""
    names = [axis.name for axis in data.axes]
    args = [
        f"{name}[oneperiod]" if name in ("time", "angle") else f"{name}[smallestperiod]"
        for name in names
    ]
    result = data.get_along(*args, is_squeeze=False)
    values = np.asarray(result[data.symbol])
    for index, name in enumerate(names):
        if name == "time":
            values = _interp_periodic(values, np.asarray(result["time"]), time, index)
        elif name == "angle" and angle is not None:
            values = _interp_periodic(values, np.asarray(result["angle"]), angle, index)
    return values


def _time_ratio(Time: Data, Time_LUT: Data) -> float:
    """Ratio of the times of the table to the times of the simulation at the same electrical angles (``angle_elec``
    normalization: the inverse ratio of the electrical frequencies)"""
    norm = Time.normalizations.get("angle_elec")
    norm_LUT = Time_LUT.normalizations.get("angle_elec")
    if norm is None or norm_LUT is None:
        raise ValueError(
            "The time axes of the simulation and of the look-up table need the angle_elec normalization"
        )
    rotor = Time.normalizations.get("angle_rotor")
    rotor_LUT = Time_LUT.normalizations.get("angle_rotor")
    if rotor is not None and rotor_LUT is not None:
        if np.sign(rotor.slope) != np.sign(rotor_LUT.slope) or not np.isclose(  # ty: ignore[unresolved-attribute]
            rotor.offset,  # ty: ignore[unresolved-attribute]
            rotor_LUT.offset,  # ty: ignore[unresolved-attribute]
        ):
            raise ValueError(
                "The rotor of the simulation does not start or turn as the one of the look-up table"
                " (Input.rot_dir, Input.angle_rotor_initial)"
            )
    ratio = norm_LUT.ref / norm.ref
    if ratio <= 0:
        raise ValueError(
            "The currents of the simulation do not turn as the ones of the look-up table (Input.current_dir)"
        )
    return float(ratio)


def _weighted_field(
    fields: list, weights: list[np.ndarray], *, time: np.ndarray, Time: Data
):
    """Field of a mesh solution (DataND, or VectorField of DataND) weighted, on the time axis of the simulation"""
    if isinstance(fields[0], VectorField):
        result = fields[0].model_copy(deep=True)
        result.components = {
            key: _weighted_field(
                [field.components[key] for field in fields],
                weights,
                time=time,
                Time=Time,
            )
            for key in fields[0].components
        }
        return result
    field: DataND = fields[0]
    values = _weighted_sum(fields, weights, time=time)
    # The other axes as stored (the values on their smallest period)
    axes = [
        (Time if axis.name == "time" else axis).model_copy(deep=True)
        for axis in field.axes
    ]
    return field.model_copy(update={"axes": axes, "values": values})


def _weighted_sum(
    data_list: list[DataND],
    weights: list[np.ndarray],
    *,
    time: np.ndarray,
    angle: np.ndarray | None = None,
) -> np.ndarray:
    """Sum of quantities of the simulations of the table, each at the times (and angles) of the table, multiplied by
    their weights on the time steps (the mean weight for a quantity without time axis)"""
    total = None
    for data, weight in zip(data_list, weights, strict=True):
        values = _interp_values(data, time=time, angle=angle)
        names = [axis.name for axis in data.axes]
        if "time" in names:
            shape = [1] * values.ndim
            shape[names.index("time")] = -1
            term = weight.reshape(shape) * values
        else:
            term = float(np.mean(weight)) * values
        if total is not None and term.shape != total.shape:
            raise ValueError(
                f"The quantity {data.symbol} of the simulations of the look-up table differs in size: {term.shape}"
                f" and {total.shape} (meshes of different sizes: compute the table reusing the FEMM file)"
            )
        total = term if total is None else total + term
    assert total is not None  # At least one simulation of the table
    return total
