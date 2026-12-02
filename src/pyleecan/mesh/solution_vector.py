from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.check import needed
from pyleecan._core.logger_context import get_logger
from pyleecan.mesh.solution import Solution
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_nd import DataND
from pyleecan.scidatatool.data_time import DataTime
from pyleecan.scidatatool.vector_field import VectorField

if TYPE_CHECKING:
    from pyleecan.mesh.solution_mat import SolutionMat


class SolutionVector(Solution):
    """Define a Solution with SciDataTool objects.

    Attributes
    ----------
    field : VectorField or None
        Data object containing the numerical values of a solution. One of the axis must be "Indices", a list of indices. If the solution is a vector, one of the axis must be "Direction", values ['x','y'] for example.
        Default: None
    """

    field: VectorField | None = None
    """Data object containing the numerical values of a solution. One of the axis must be "Indices", a list of indices. If the solution is a vector, one of the axis must be "Direction", values [\'x\',\'y\'] for example."""

    @staticmethod
    def build_solution_vector(
        field: np.ndarray,
        axis_list: list,
        name: str = "",
        symbol: str = "",
        unit: str = "",
        is_real: bool = True,
        type_element: str = "triangle",
    ) -> SolutionVector:
        """Build a SolutionVector object

        Parameters
        ----------
        field : ndarray
            a vector vield
        axis_list : list
            a list of SciDataTool axis
        name : str
            Name of the field
        symbol : str
            Symbol of the field
        unit : str
            Unit of the field
        is_real : bool
            True if the signal is real (positive frequencies only)
        type_element : str
            Type of the elements of the mesh ("triangle", "quad"...)

        Returns
        -------
        solution: SolutionVector
            a SolutionVector object
        """

        if axis_list[0].name == "time":
            DataClass = DataTime
        elif axis_list[0].name == "freqs":
            DataClass = DataFreq
        else:
            DataClass = DataND

        components: dict[str, DataND] = {}

        x_data = DataClass(
            name=name,
            unit=unit,
            symbol=symbol + "x",
            axes=axis_list,
            values=field[..., 0],
            is_real=is_real,
        )
        components["comp_x"] = x_data

        y_data = DataClass(
            name=name,
            unit=unit,
            symbol=symbol + "y",
            axes=axis_list,
            values=field[..., 1],
            is_real=is_real,
        )
        components["comp_y"] = y_data

        if field.shape[-1] == 3 and not np.all(field[..., 2] == 0):
            z_data = DataClass(
                name=name,
                unit=unit,
                symbol=symbol + "z",
                axes=axis_list,
                values=field[..., 2],
                is_real=is_real,
            )
            components["comp_z"] = z_data

        vectorfield = VectorField(name=name, symbol=symbol, components=components)

        solution = SolutionVector(
            field=vectorfield, label=symbol, type_element=type_element
        )

        return solution

    def get_axes_list(self, *args) -> tuple[list, list]:
        """Get the axis of variables stored in Solution.

        Parameters
        ----------
        self : SolutionVector
            an SolutionVector object
        *args : list
            Axes requested by the user, their units and values (optional)

        Returns
        -------
        field: array
            an array of field values

        """

        # Build axis list
        ax_name = []
        ax_size = []

        axes = needed(self.field, "field").get_axes(*args)

        if "comp_x" in needed(self.field, "field").components:
            comp = needed(self.field, "field").components["comp_x"]
        elif "radial" in needed(self.field, "field").components:
            comp = needed(self.field, "field").components["radial"]
        else:
            raise Exception(
                "self.field.components shall have either comp_x or radial key"
            )

        for axis in axes:
            ax_name.append(axis.name)
            ax_size.append(axis.get_length())

        ax_name.append("component")
        ax_size.append(len(needed(self.field, "field").components))

        return ax_name, ax_size

    def get_field(
        self, *args, is_squeeze: bool = False, node=None, is_rthetaz: bool = False
    ) -> np.ndarray:
        """Get the value of variables stored in Solution.

        Parameters
        ----------
        self : SolutionVector
            an SolutionVector object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        is_squeeze : bool
            True to remove the dimensions of length 1 of the values
        node : array of float
            Node of the mesh (optional)
        is_rthetaz : bool
            cylindrical coordinates

        Returns
        -------
        field: array
            an array of field values

        """
        # if len(args) == 1 and type(args[0]) == tuple:
        #     args = args[0]

        if is_squeeze:
            axname, axsize = self.get_axes_list(*args)
        else:
            axname, axsize = self.get_axes_list()

        components = needed(self.field, "field").components
        ind_0 = axname.index("component")

        field_list = []
        if "comp_x" in components:
            results = needed(self.field, "field").get_xyz_along(
                args, is_squeeze=is_squeeze
            )

            if "comp_x" in results:
                field_list.append(results["comp_x"])

            if "comp_y" in results:
                field_list.append(results["comp_y"])

            if "comp_z" in results and self.dimension == 3:
                field_list.append(results["comp_z"])

        else:
            results = needed(self.field, "field").get_rphiz_along(
                args, is_squeeze=is_squeeze
            )

            if "radial" in results:
                field_list.append(results["radial"])

            if "tangential" in results:
                field_list.append(results["tangential"])

            if "axial" in results and self.dimension == 3:  # (r, phi, z)
                field_list.append(results["axial"])

        field = np.array(field_list)
        field = np.moveaxis(field, 0, ind_0)

        return field

    def get_solution(self, indice=None) -> SolutionVector:
        """Return a copy of the solution with the option to only include specified indices.

        Parameters
        ----------
        self : SolutionVector
            a SolutionVector object
        indice : list
            list of indices, if list is empty or None all indices are included

        Returns
        -------
        solution: SolutionMat
            solution

        """
        logger = get_logger(self)

        # create copy to directly manipulate data
        solution = self.model_copy(deep=True)

        if indice:
            for field in needed(solution.field, "field").components.values():
                # get axes data
                axes = needed(field.axes, "axes")
                axes_names = [axis.name for axis in axes]
                ax_idx = axes_names.index("indice")

                org_indice = axes[ax_idx].get_values()

                if set(indice) - set(org_indice):
                    logger.warning(
                        "At least one input indice is not part of the solution. "
                        + "Respective indice will be skipped."
                    )

                # skip indice that are not part of the solution
                new_indice = [ii for ii in indice if ii in org_indice]

                # create requested axes list to get field values (see SciDataTool ref.)
                args = [
                    name + "[smallestperiod]" if name != "indice" else name
                    for name in axes_names
                ]
                args[ax_idx] += "=axis_data"

                # get the field values
                field_dict = field.get_along(*args, axis_data={"indice": new_indice})

                # set new indice axis
                axes[ax_idx] = Data1D(
                    values=new_indice,
                    is_components=axes[ax_idx].is_components,
                    symmetries=axes[ax_idx].symmetries,
                    symbol=axes[ax_idx].symbol,
                    name=axes[ax_idx].name,
                    unit=axes[ax_idx].unit,
                    normalizations=axes[ax_idx].normalizations,
                )

                # set new field data
                field.values = field_dict[field.symbol]

        return solution
