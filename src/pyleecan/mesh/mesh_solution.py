    from pyleecan.Classes.Solution import Solution
    from typing import Hashable


    def __getitem__(self, label: Hashable) -> Solution:
        """Mimic dict behaviour

        Parameters
        ----------
        label : str
            label of the solution

        Returns
        -------
        Solution
            solution stored in solution_dict
        """
        try:
            return self.solution_dict[label]
        except KeyError:
            keys = list(self.keys())
            if keys:
                raise KeyError(
                    f'Wrong solution label "{label}", please use one of the following values: {keys}.'
                )
            else:
                raise KeyError(
                    f'Wrong solution label "{label}", the MeshSolution is empty.'
                )
    from typing import Iterator


    def __iter__(self) -> Iterator[str]:
        """Mimic dict behaviour"""
        return iter(self.solution_dict)
    from typing import Hashable
    from pyleecan.Classes.Solution import Solution


    def __setitem__(self, label: Hashable, solution: Solution) -> None:
        """Mimic dict behaviour self[__key] = __value"""
        if label in self.solution_dict:
            self.replace_solution(solution, label)
        else:
            self.add_solution(solution, label)
    from typing import Optional

    from pyleecan.Classes.Solution import Solution


    def add_solution(self, solution: Solution, label: Optional[str] = "") -> None:
        """Add a solution to its solution_dict

        Parameters
        ----------
        solution : Solution
            solution to add
        label : Optional[str], optional
            label of the solution, by default ""

        Raises
        ------
        ValueError
            The solution label must be unique
        """
        if not label:
            label = solution.label

        if label in self.keys():
            raise ValueError(f'A solution with label "{label}" is already in MeshSolution.')

        self.solution_dict[label] = solution
    # -*- coding: utf-8 -*-
    from scipy.io import savemat
    import os
    from ....Functions.GUI.log_error import log_error


    def export_to_mat(self, save_path):
        """Save mesh and all solutions to a .mat file

        Parameters
        ----------
        self : MeshSolution
            an MeshSolution object
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None

        """
        # Check if extension file is .mat
        save_path_L = save_path.split(".")
        if len(save_path_L) == 1:
            save_path = f"{save_path_L[0]}.mat"
        else:
            if save_path_L[-1] != "mat":
                err_msg = f"Error save path extension is not .mat"
                log_error(
                    self,
                    err_msg,
                    self.mesh.get_logger(),
                    is_popup=False,
                    is_warning=False,
                )

        # Check if save_path exist
        save_path_2 = os.path.dirname(save_path)

        if not os.path.isdir(save_path_2):
            raise Exception(
                f"Error while saving mesh solution, save path doesn't exist: {save_path}"
            )

        # dict to save
        mesh_dict = dict()
        mesh_dict["mesh"] = {}
        mesh_dict["mesh"]["points_coordinates"] = self.mesh.get_mesh_pv().points
        mesh_dict["mesh"]["cells_connectivity"] = self.mesh.get_mesh_pv().cells

        mesh_dict["solution"] = {}
        for key in self.solution_dict:
            mesh_dict["solution"][key] = self.solution_dict[f"{key}"].as_dict()

        # To save meshsolution in file .mat, dict mesh_dict must not have value = None and value = {} (empty dict)
        mesh_dict["solution"] = del_value_None(mesh_dict["solution"])
        # Save result
        savemat(save_path, mesh_dict)


    def del_value_None(mesh_dict):
        """Delate value set at None in dict

        Parameters
        ----------
        mesh_dict : dict
            dict Mesh Solution

        """
        for key, value in mesh_dict.items():
            if isinstance(value, dict):
                if len(mesh_dict[key]) == 0:
                    mesh_dict.pop(key)
                    del_value_None(mesh_dict)
                    break

                else:
                    del_value_None(mesh_dict[key])

            elif isinstance(value, list):
                for ele in value:
                    if isinstance(ele, dict):
                        del_value_None(ele)

            elif value == None:
                del mesh_dict[key]
                del_value_None(mesh_dict)
                break

        return mesh_dict
    from numpy import (
        zeros,
        hstack,
    )


    def get_deflection(self, *args, label, indices, field_name):
        """Get the vector field, the field name and the corresponding pyvista mesh in format adapted to a glyph plot.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            a label
        indices : list
            list of the points to extract (optional)
        field_name : str
            title of the field to display on plot

        Returns
        -------
        vect_field : ndaray
            vector field to plot
        field_normal_amp : ndarray
            scalar field which is the normal/radial component of vect_field (to adjust the colormap)
        field_name : str
            name of the field
        mesh_pv : UnstructuredGrid
            pyvista mesh to plot
        """
        # Get mesh_pv and field

        # Try to get normal field, else use radial
        try:
            mesh_pv, field_normal_amp, field_name = self.get_mesh_field_pv(
                *args,
                label=label,
                indices=indices,
                field_name=field_name,
                is_normal=True,
            )
        except:
            mesh_pv, field_normal_amp, field_name = self.get_mesh_field_pv(
                *args,
                label=label,
                indices=indices,
                field_name=field_name,
                is_radial=True,
            )

        _, vect_field, _ = self.get_mesh_field_pv(
            *args,
            label=label,
            indices=indices,
            field_name=field_name,
        )

        solution = self.get_solution(
            label=label,
        )

        axes_list = solution.get_axes_list(*args)

        # Add third dimension if needed
        ind = axes_list[0].index("component")
        if axes_list[1][ind] == 2:
            vect_field = hstack((vect_field, zeros((vect_field.shape[0], 1))))

        if field_name is None:
            field_name = label if label is not None else "Field"

        return vect_field, field_normal_amp, field_name, mesh_pv
    # -*- coding: utf-8 -*-

    from ....Classes.SolutionVector import SolutionVector
    from ....Classes.MeshMat import MeshMat
    from ....Classes.MeshVTK import MeshVTK
    from ....Functions.Structural.conversions import DimError, cart2pol, pol2cart
    from numpy import (
        einsum,
        sqrt,
        zeros,
        squeeze,
        real,
        imag,
        sum as np_sum,
        abs as np_abs,
        swapaxes,
        reshape,
    )


    def get_field(
        self,
        *args_list,
        label=None,
        indices=None,
        is_rthetaz=False,
        is_pol2cart=False,
        is_radial=False,
        is_normal=False,
        is_rms=False,
        is_center=False,
        is_surf=False,
        is_squeeze=True,
    ):
        """Return the solution corresponding to a label.

        Parameters
        ----------
        self : MeshSolution
            an MeshSolution object
        *args_list: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            label of the solution
        indices : list
            list of indices to extract from mesh and field
        is_rthetaz : bool
            cylindrical coordinates
        is_radial : bool
            radial component only
        is_normal : bool
            normal component only (on nodes or centers)
        is_rms : bool
            rms over surface sum((F.n)**2 dS)/S
        is_center : bool
            field at element centers
        is_surf : bool
            field over outer surface
        is_squeeze : bool
            squeeze the output result

        Returns
        -------
        result : ndarray
            field

        """
        # if len(args_list) == 1 and type(args_list[0]) == tuple:
        #     args_list = args_list[0]  # if called from another script with *arg_list

        # Get field
        solution = self.get_solution(label=label)

        axes_list = solution.get_axes_list(*args_list)
        ax_names = axes_list[0]

        field = solution.get_field(
            *args_list, is_squeeze=False
        )  # Don't use is_squeeze = is_squeeze here!

        if (
            isinstance(solution, SolutionVector)
            and "comp_x" not in solution.field.components
        ):
            is_pol2cart = True

        # Enforce indice from those contained in MeshSolution if not None

        if self.group is not None and "output_nodes" in self.group and indices is None:
            indices_normals = self.group["output_nodes"]
        else:
            indices_normals = indices

        # Check dimensions
        shape = field.shape
        is_other_dim = False

        ## Check the existing axes and put indice and component in first position to ease transformation.
        if axes_list[0] is not None:
            # Swap axis indice position
            if "indice" in axes_list[0]:
                ind_indices0 = axes_list[0].index("indice")
                axes_list[0][0], axes_list[0][ind_indices0] = (
                    axes_list[0][ind_indices0],
                    axes_list[0][0],
                )  # names swap
                axes_list[1][0], axes_list[1][ind_indices0] = (
                    axes_list[1][ind_indices0],
                    axes_list[1][0],
                )  # length swap
                field = swapaxes(field, 0, ind_indices0)  # field axis swap
                ind_indices = 0

            else:
                raise Exception(
                    "ERROR, MeshSolution axes list should contain 'indice' axis"
                )

            if "component" in axes_list[0]:
                # Index of component axis (degree of freedom)
                ind_component0 = axes_list[0].index("component")
                axes_list[0][1], axes_list[0][ind_component0] = (
                    axes_list[0][ind_component0],
                    axes_list[0][1],
                )  # names swap
                axes_list[1][1], axes_list[1][ind_component0] = (
                    axes_list[1][ind_component0],
                    axes_list[1][1],
                )  # length swap
                field = swapaxes(field, 1, ind_component0)  # field axis swap
                ind_component = 1
            else:
                ind_component = None

            # Init list of indices of axes that are not "component", "indice",
            ind_otherdim = [i for i in range(len(axes_list[1]))]
            ind_otherdim.pop(ind_indices)
            if ind_component is not None:
                ind_otherdim.pop(ind_component - 1)

        ## Define the type of transformation
        is_recursive = False  # If there is at least one transformation, switch to true.

        if indices is not None:
            is_recursive = True

        if is_radial:
            is_rthetaz = True
            is_recursive = True

        if is_rms:
            is_center = True
            is_normal = True
            is_recursive = True
        # if is_normal:
        #     is_surf = True
        if is_rthetaz or is_normal:
            if ind_component is None:
                raise DimError("The field should be a vector field")

        # Get mesh if necessary
        if is_center or is_normal or is_rthetaz or is_surf or is_pol2cart:
            is_recursive = True
            # Get the mesh
            mesh = self.mesh
            mesh_pv = mesh.get_mesh_pv(indices=indices_normals)
            if isinstance(mesh, MeshMat):
                mesh = MeshVTK(mesh=mesh_pv, is_pyvista_mesh=True)
        else:
            mesh, mesh_pv = None, None
        # Get nodes coordinates if necessary
        if is_rthetaz or is_pol2cart:
            is_recursive = True
            points = mesh.get_node_coordinate(indices=indices)
        else:
            points = None
        # Get normals if necessary
        if is_normal and is_center:
            is_recursive = True
            # Get normals
            normals = mesh.get_normals(indices=indices_normals)
        elif is_normal:
            is_recursive = True
            normals = mesh.get_normals(indices=indices_normals, loc="point")
        else:
            normals = None
        # Get element area if necessary
        if is_rms:
            cell_area = mesh.get_element_area(indices=indices)
        else:
            cell_area = None

        ## Perform the transformation
        shape_result = axes_list[1]

        if is_recursive:
            if is_center:
                shape_result[ind_indices] = mesh_pv.n_cells
            elif indices_normals is not None:
                shape_result[ind_indices] = len(indices_normals)

            if is_rms:
                shape_result[ind_indices] = 1

            if is_radial or is_rms or is_normal:
                shape_result[ind_component] = 1

            shape_otherdim = [shape_result[ii] for ii in ind_otherdim]

            result = apply_normal_center_surf_vectorfield(
                field,
                ind_otherdim,
                shape_otherdim,
                is_center,
                is_normal,
                is_surf,
                is_rms,
                is_rthetaz,
                is_radial,
                is_pol2cart,
                mesh_pv,
                normals,
                points,
                cell_area,
                shape_result,
                field.dtype,
                indices,
                ind_indices,
            )
        else:
            result = field  # No transformation

        # Reverse axes swaps (to match with get_axes_list)
        if ind_component is not None:
            result = swapaxes(result, 1, ind_component0)
        result = swapaxes(result, 0, ind_indices0)

        if is_squeeze:
            result = squeeze(result)
            if shape_result[ind_indices] == 1:
                # Re add node dimension which has been squeezed if there is only one node
                result = result[None, ...]

        return result


    def apply_normal_center_surf_vectorfield(
        field,
        ind_otherdim,
        shape_otherdim,
        is_center,
        is_normal,
        is_surf,
        is_rms,
        is_rthetaz,
        is_radial,
        is_pol2cart,
        mesh_pv,
        normals,
        points,
        cell_area,
        shape_result,
        dtype,
        indices,
        ind_indices,
    ):
        """Perform the required operation on the input field by performing a recursive call on all axes.
        This function is necessary as pyvista operators require field with only indice axis (and component axis).

        Parameters
        ----------
        field : ndarray
            a vector field
        is_center : bool
            field at element centers
        indices : list
            list of indices to extract from mesh and field
        is_rthetaz : bool
            cylindrical coordinates
        is_radial : bool
            radial component only
        is_normal : bool
            normal component only (on nodes or centers)
        is_rms : bool
            rms over surface sum((F.n)**2 dS)/S

        is_surf : bool
            field over outer surface

        Returns
        -------
        result : ndarray
            field

        """

        new_ind_otherdim = list(ind_otherdim)

        if len(ind_otherdim) == 0:
            # Reduce field to requested indices
            if indices is not None:
                field = field.take(indices, axis=ind_indices)

            if is_center:
                # Add field to mesh
                if field.dtype == float:
                    mesh_pv["real"] = field
                else:
                    mesh_pv["real"] = real(field)
                    mesh_pv["imag"] = imag(field)
                if is_center:
                    # Points to centers
                    mesh_cell = mesh_pv.point_data_to_cell_data()
                else:
                    mesh_cell = mesh_pv
            if is_surf:
                # Extract surface
                surf = mesh_cell.extract_geometry()
                if field.dtype == float:
                    field = surf["real"]
                else:
                    field = surf["real"] + 1j * surf["imag"]
            elif is_center:
                if field.dtype == float:
                    field = mesh_cell["real"]
                else:
                    field = mesh_cell["real"] + 1j * mesh_cell["imag"]

            # Project on normals if necessary
            if is_normal:
                field = einsum("ij,ij->i", normals, field)
            # rms computation
            if is_rms:
                field = sqrt(np_sum(np_abs(field**2) * cell_area) / np_sum(cell_area))
            # Coordinates
            if is_rthetaz:
                field = cart2pol(field, points)
            if is_radial:
                field = field[:, 0]
            if is_pol2cart and not is_radial:
                field = pol2cart(field, points)

            field = reshape(field, shape_result)

            return field

        else:
            result = zeros(shape_result, dtype=dtype)

            for i in range(shape_otherdim[-1]):
                field_i = field.take((i), axis=new_ind_otherdim[-1])

                ind_other_dim_i = list(new_ind_otherdim)
                ind_other_dim_i.pop()
                shape_otherdim_i = list(shape_otherdim)
                shape_otherdim_i.pop()
                shape_result_i = list(shape_result)
                shape_result_i.pop(new_ind_otherdim[-1])

                result[..., i] = apply_normal_center_surf_vectorfield(
                    field_i,
                    ind_other_dim_i,
                    shape_otherdim_i,
                    is_center,
                    is_normal,
                    is_surf,
                    is_rms,
                    is_rthetaz,
                    is_radial,
                    is_pol2cart,
                    mesh_pv,
                    normals,
                    points,
                    cell_area,
                    shape_result_i,
                    dtype,
                    indices,
                    ind_indices,
                )

            return result
    from numpy import (
        zeros,
        hstack,
        real,
    )


    def get_glyph(self, *args, label, indices, field_name):
        """Get the vector field, the field name and the corresponding pyvista mesh in format adapted to a glyph plot.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            a label
        indices : list
            list of the points to extract (optional)
        field_name : str
            title of the field to display on plot

        Returns
        -------
        vect_field : ndaray
            field to plot
        field_name : str
            name of the field
        mesh_pv : UnstructuredGrid
            pyvista mesh to plot
        """
        # Get mesh_pv and field

        # Get the mesh
        mesh_pv, vect_field, _ = self.get_mesh_field_pv(
            *args,
            label=label,
            indices=indices,
            field_name=field_name,
        )

        solution = self.get_solution(
            label=label,
        )

        axes_list = solution.get_axes_list(*args)

        # Add third dimension if needed
        ind = axes_list[0].index("component")
        if axes_list[1][ind] == 2:
            vect_field = hstack((vect_field, zeros((vect_field.shape[0], 1))))
            is_2D = True
        else:
            is_2D = False

        if field_name is None:
            field_name = label if label is not None else "Field"
            # if self.dimension:
            #     p.view_xy()

        return vect_field, field_name, mesh_pv, is_2D
