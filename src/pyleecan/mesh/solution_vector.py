    # -*- coding: utf-8 -*-
    import numpy as np

    from pyleecan.Functions.make_ndarray_equal import make_ndarray_equal


    def get_axes_list(self, *args):
        """Get the axis of variables stored in Solution.

        Parameters
        ----------
        self : SolutionVector
            an SolutionVector object
        field_name : str
            name of the field to return

        Returns
        -------
        field: array
            an array of field values

        """

        # Build axis list
        ax_name = list()
        ax_size = list()

        axes = self.field.get_axes(*args)

        if "comp_x" in self.field.components:
            comp = self.field.components["comp_x"]
        elif "radial" in self.field.components:
            comp = self.field.components["radial"]
        else:
            raise Exception(
                "self.field.components shall have either " "comp_x" " or " "radial" " key"
            )

        for axis in axes:
            ax_name.append(axis.name)
            ax_size.append(axis.get_length())

        ax_name.append("component")
        ax_size.append(len(self.field.components))

        return ax_name, ax_size
    # -*- coding: utf-8 -*-
    import numpy as np

    from ....Functions.Structural.conversions import pol2cart


    def get_field(self, *args, is_squeeze=False, node=None, is_rthetaz=False):
        """Get the value of variables stored in Solution.

        Parameters
        ----------
        self : SolutionVector
            an SolutionVector object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        nodes : array of float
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

        components = self.field.components
        ind_0 = axname.index("component")

        field_list = list()
        if "comp_x" in components:
            results = self.field.get_xyz_along(args, is_squeeze=is_squeeze)

            if "comp_x" in results:
                field_list.append(results["comp_x"])

            if "comp_y" in results:
                field_list.append(results["comp_y"])

            if "comp_z" in results and self.dimension == 3:
                field_list.append(results["comp_z"])

        else:
            results = self.field.get_rphiz_along(args, is_squeeze=is_squeeze)

            if "radial" in results:
                field_list.append(results["radial"])

            if "axial" in results and self.dimension == 3:
                field_list.append(results["axial"])

            # if "circ" in results:
            #     field_dict["1"] = results["circ"]

            if "tangential" in results:
                field_list.append(results["tangential"])

        field = np.array(field_list)
        field = np.moveaxis(field, 0, ind_0)

        return field
    from ....Classes.Data1D import Data1D


    def get_solution(self, indice=None):
        """Return a copy of the solution with the option to only include specified indices.

        Parameters
        ----------
        self : SolutionVector
            a SolutionVector object
        indices : list
            list of indices, if list is empty or None all indices are included

        Returns
        -------
        solution: SolutionMat
            solution

        """
        logger = self.get_logger()

        # create copy to directly manipulate data
        solution = self.copy()

        if indice:
            for field in solution.field.components.values():
                # get axes data
                axes = field.axes
                axes_names = [axis.name for axis in field.axes]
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
    from numpy import all as np_all
    from ...Classes.DataFreq import DataFreq
    from ...Classes.DataND import DataND
    from ...Classes.DataTime import DataTime
    from ...Classes.VectorField import VectorField

    from ...Classes.SolutionVector import SolutionVector


    def build_solution_vector(
        field, axis_list, name="", symbol="", unit="", is_real=True, type_element="triangle"
    ) -> SolutionVector:
        """Build a SolutionVector object

        Parameters
        ----------
        field : ndarray
            a vector vield
        axis_list : list
            a list of SciDataTool axis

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

        components = {}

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

        if field.shape[-1] == 3 and not np_all(field[..., 2] == 0):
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
