"""Input to skip the magnetic module and start with the mechanical one."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from pydantic import Field

from pyleecan._core.errors import InputError
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.import_data.import_matrix_xls import ImportMatrixXls
from pyleecan.output.out_mag import OutMag
from pyleecan.scidatatool.data_pattern import DataPattern
from pyleecan.scidatatool.vector_field import VectorField
from pyleecan.simulation.input import Input
from pyleecan.simulation.input_current import InputCurrent

if TYPE_CHECKING:
    from pyleecan.output.output import Output
    from pyleecan.simulation.simulation import Simulation


class InputFlux(InputCurrent):
    """Input to skip the magnetic module and start with the mechanical one

    Attributes
    ----------
    per_a : int
        Angle periodicity
        Default: 1
    per_t : int
        Time periodicity
        Default: 1
    is_antiper_a : bool
        If angle is antiperiodic
        Default: False
    is_antiper_t : bool
        If time is antiperiodic
        Default: False
    B_dict : dict or None
        Dict of Import objects or lists for each component of the flux
        Default: None
    unit : str or None
        Unit of the flux if not T
        Default: None
    slice : ndarray or None
        Slice axis values
        Unit: m; Default: None
    B_enforced : VectorField or None
        Airgap flux density as VectorField object
        Default: None
    """

    per_a: int = 1
    """Angle periodicity"""
    per_t: int = 1
    """Time periodicity"""
    is_antiper_a: bool = False
    """If angle is antiperiodic"""
    is_antiper_t: bool = False
    """If time is antiperiodic"""
    B_dict: dict[str, Any] | None = None
    """Dict of Import objects or lists for each component of the flux"""
    unit: str | None = None
    """Unit of the flux if not T"""
    slice: NDArray | None = Field(default=None, json_schema_extra={"unit": "m"})
    """Slice axis values"""
    B_enforced: VectorField | None = None
    """Airgap flux density as VectorField object"""

    def gen_input(
        self,
        *,
        simu: Simulation,
        output: Output,
        VERBOSE_KEY={"B_{rad}": "Radial", "B_{circ}": "Tangential", "B_{ax}": "Axial"},
    ) -> None:
        """Generate the input for the force/stress module (magnetic output)

        Parameters
        ----------
        self : InputFlux
            An InputFlux object
        simu : Simulation
            Simulation holding the input
        output : Output
            Output of the simulation
        VERBOSE_KEY : dict
            Names of the components, for the log
        """

        # Call InputCurrent.gen_input()
        InputCurrent.gen_input(self, simu=simu, output=output)

        if simu.machine is not None:
            machine = simu.machine
        else:
            raise Exception("Cannot import flux if simu.machine is None")

        logger = get_logger(simu)

        # Import flux components
        out_mag = OutMag()
        if self.B_enforced is None:
            per_a = self.per_a
            per_t = self.per_t
            is_antiper_a = self.is_antiper_a
            is_antiper_t = self.is_antiper_t
            out_dict = {}
            if self.B_dict is None:
                raise InputError(
                    "InputFlux.B_dict is not set: give the flux density to import (or B_enforced)"
                )
            for key, comp in self.B_dict.items():
                if isinstance(comp, list):
                    # One import for each slice
                    data_list = [B_import.get_data() for B_import in comp]
                    axes_values = {}
                    if isinstance(data_list[0], tuple):  # With its axes
                        axes_values = data_list[0][1]
                        data_list = [data[0] for data in data_list]
                    B_comp = np.stack(data_list, axis=-1)
                    if self.slice is not None:
                        axes_values["slice"] = self.slice
                    else:
                        axes_values["slice"] = np.arange(len(comp))
                elif isinstance(comp, ImportMatrixXls):
                    # Only this one is used to import flux from excel files
                    logger.info(
                        "Importing "
                        + VERBOSE_KEY[key].lower()
                        + " flux from "
                        + comp.file_path
                    )
                    data = comp.get_data()
                    # The axes are given by axes_colrows
                    B_comp, axes_values = (
                        data if isinstance(data, tuple) else (data, {})
                    )

                else:
                    B_comp = comp.get_data()
                    axes_values = {}
                if len(B_comp.shape) < 3:
                    B_comp = B_comp[..., None]

                out_dict[key] = B_comp

            # Create import object for time values
            if self.time is None and "time" in axes_values:
                self.time = ImportMatrixVal(value=axes_values["time"])

            # Create import object for angle values
            if self.angle is None and "angle" in axes_values:
                self.angle = ImportMatrixVal(value=axes_values["angle"])

            # Calculate time and angle axes
            axes_dict = Input.comp_axes(
                self,
                axes_list=["time", "angle"],
                per_a=per_a,
                is_antiper_a=is_antiper_a,
                per_t=per_t,
                is_antiper_t=is_antiper_t,
                simu=simu,
                output=output,
            )

            # Compute slices and angles
            if "slice" in axes_values and len(axes_values["slice"]) > 1:
                z = np.asarray(axes_values.get("z", axes_values["slice"]), dtype=float)
                indices = list(range(z.size))
                Slice = DataPattern(
                    name="z",
                    unit="m",
                    values=z,
                    rebuild_indices=indices,
                    unique_indices=indices,
                    values_whole=z,
                )
            else:
                # Single slice
                L1 = simu.machine.rotor.L1
                Slice = DataPattern(
                    name="z",
                    unit="m",
                    values=np.array([-L1 / 2], dtype=float),
                    rebuild_indices=[0, 0],
                    unique_indices=[0],
                    values_whole=np.array([-L1 / 2, L1 / 2], dtype=float),
                )

            # Store in axes_dict
            axes_dict["z"] = Slice

            # Save the Output in the correct place
            out_mag.store(out_dict=out_dict, axes_dict=axes_dict, output=output)

        else:
            # Enforce input VectorField
            out_mag.B = self.B_enforced
            out_mag.axes_dict = {}
            axes_list = self.B_enforced.get_axes()
            for ax in axes_list:
                out_mag.axes_dict[ax.name] = ax.model_copy(deep=True)

        output.mag = out_mag
