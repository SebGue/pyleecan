from ....classes_common.logger_context import get_logger
import os

from meshio import read
import numpy as np

from ....Classes_pydantic.scidatatool.data_1d import Data1D
from ....Classes_pydantic.scidatatool.data_time import DataTime
from ....Classes_pydantic.mesh.mesh_solution import MeshSolution
from ....Classes_pydantic.mesh.mesh_vtk import MeshVTK
from ....Classes_pydantic.scidatatool.norm_ref import NormRef as Norm_ref
from ....Classes_pydantic.mesh.solution_data import SolutionData
from ....Classes_pydantic.mesh.solution_vector import SolutionVector
from ....Classes_pydantic.scidatatool.vector_field import VectorField
from . import ElmerResultsVTUError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data_nd import DataND

# TODO add groups, see get_meshsolution of MagFEMM


def build_meshsolution(self) -> MeshSolution:
    """Get the mesh and solution data from an Elmer VTU results file

    Parameters
    ----------
    self : ElmerResultsVTU
        a ElmerResultsVTU object

    Returns
    -------
    meshsol: MeshSolution
        Mesh solution built from the results

    """
    # create meshsolution
    meshsol = MeshSolution(label=self.label)

    # get the mesh
    save_path, fn = os.path.split(self.file_path)
    file_name, file_ext = os.path.splitext(fn)
    if file_ext != ".vtu":
        raise ElmerResultsVTUError("ElmerResultsVTU: Results file must be of type VTU.")

    meshvtk = MeshVTK(path=save_path, name=file_name, format="vtu")
    # TODO maybe convert to MeshMat before
    meshsol.mesh = meshvtk

    # get the solution data on the mesh
    meshsolvtu = read(self.file_path)
    pt_data = meshsolvtu.point_data  # point_data is of type dict

    # setup axes
    indices = np.arange(meshsolvtu.points.shape[0])
    Indices = Data1D(name="indice", values=indices, is_components=True)

    # store only data from store dict if available
    comp_ext = ["x", "y", "z"]

    for key, value in pt_data.items():
        # check if value should be stored
        if key in self.store_dict.keys():
            siz = value.shape[1]
            # only regard max. 3 components
            if siz > 3:
                get_logger(self).warning(
                    f'ElmerResultsVTU.build_meshsolution(): size of data "{key}" > 3'
                    + " - "
                    + "Data will be truncated."
                )
                siz = 3

            components = []
            comp_name = []

            # loop though components
            for i in range(siz):
                # setup name, symbol and component name extension
                if siz == 1:
                    ext = ""
                else:
                    ext = comp_ext[i]

                # setup data object
                data = DataTime(
                    name=self.store_dict[key]["name"] + " " + ext,
                    unit=self.store_dict[key]["unit"],
                    symbol=self.store_dict[key]["symbol"] + ext,
                    axes=[Indices],
                    values=value[:, i],
                    normalizations={"ref": Norm_ref(ref=self.store_dict[key]["norm"])},
                )
                components.append(data)
                comp_name.append("comp_" + ext)

            # setup solution depending on number of field components
            if siz == 1:
                field = components[0]
                solution = SolutionData(
                    field=field,
                    type_element="point",
                    label=self.store_dict[key]["symbol"],
                )

                label = self.store_dict[key]["symbol"]
                meshsol.add_solution(solution=solution, label=label)

            else:
                comps: dict[str, DataND] = {}
                for i in range(siz):
                    comps[comp_name[i]] = components[i]
                field = VectorField(
                    name=self.store_dict[key]["name"],
                    symbol=self.store_dict[key]["symbol"],
                    components=comps,
                )
                solution = SolutionVector(
                    field=field,
                    type_element="point",
                    label=self.store_dict[key]["symbol"],
                )
                label = self.store_dict[key]["symbol"]

                meshsol.add_solution(solution=solution, label=label)

    return meshsol
