    from ....Classes.Data1D import Data1D


    def get_solution(self, indice=None):
        """Return a copy of the solution with the option to only include specified indice.

        Parameters
        ----------
        self : SolutionData
            a SolutionData object
        indice : list
            list of indice, if list is empty or None all indice are included

        Returns
        -------
        solution: SolutionMat
            solution

        """
        logger = self.get_logger()

        # create copy to directly manipulate data
        solution = self.copy()

        if indice:
            axes = solution.field.axes
            axes_names = solution.get_axes_list()[0]
            ax_idx = axes_names.index("indice")

            org_indice = axes[ax_idx].get_values()

            if set(indice) - set(org_indice):
                logger.warning(
                    "At least one input indice is not part of the solution. "
                    + "Respective indice will be skipped."
                )

            # skip indice that are not part of the solution
            new_indice = [ii for ii in indice if ii in org_indice]

            # create requested axes list to get field values (see SciDataTool slicing ref.)
            args = [
                name + "[smallestperiod]" if name != "indice" else name
                for name in axes_names
            ]
            args[ax_idx] += "=axis_data"

            # get the field values
            field_dict = solution.field.get_along(*args, axis_data={"indice": new_indice})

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
            solution.field.values = field_dict[self.field.symbol]

        return solution
    from ...Classes.DataFreq import DataFreq
    from ...Classes.DataND import DataND
    from ...Classes.DataTime import DataTime

    from ...Classes.SolutionData import SolutionData


    def build_solution_data(
        field, axis_list, name="", symbol="", unit="", is_real=True, type_element="triangle"
    ) -> SolutionData:
        """Build the MeshSolution objets from FEMM outputs.

        Parameters
        ----------
        field : ndarray
            a data field
        axis_list : list
            a list of SciDataTool axis

        Returns
        -------
        solution: SolutionData
            a SolutionData object
        """

        if axis_list[0].name == "time":
            DataClass = DataTime
        elif axis_list[0].name == "freqs":
            DataClass = DataFreq
        else:
            DataClass = DataND

        data = DataClass(
            name=name,
            unit=unit,
            symbol=symbol,
            axes=axis_list,
            values=field,
            is_real=is_real,
        )

        return SolutionData(field=data, label=symbol, type_element=type_element)
