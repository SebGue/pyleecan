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
