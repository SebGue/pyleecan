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
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data_nd import DataND
    from ....Classes_pydantic.output.output import Output


def get_meshsolution(self, output: Output) -> bool:
    """Build the MeshSolution objects from the FEA outputs.

    Parameters
    ----------
    self : MagElmer
        a MagElmer object
    output: Output
        An Output object

    Returns
    -------
    meshsol: MeshSolution
        a MeshSolution object with Elmer outputs at every time step
    """
    project_name = self.get_path_save_fea(output)
    elmermesh_folder = project_name
    meshsol = MeshSolution(label="Elmer MagnetoDynamics")
    if not self.is_get_mesh or not self.is_save_FEA:
        get_logger(self).info("MagElmer: MeshSolution is not stored by request.")
        return False

    meshvtk = MeshVTK(path=elmermesh_folder, name="step_t0002", format="vtu")
    meshsol.mesh = meshvtk

    result_filename = os.path.join(elmermesh_folder, "step_t0002.vtu")
    meshsolvtu = read(result_filename)
    # pt_data = meshsolvtu.point_data
    cell_data = meshsolvtu.cell_data

    # indices = arange(meshsolvtu.points.shape[0])
    indices = np.arange(
        meshsolvtu.cells[0].data.shape[0] + meshsolvtu.cells[1].data.shape[0]
    )

    Indices = Data1D(name="indice", values=indices, is_components=True)
    # store_dict = {
    #     "magnetic vector potential": {
    #         "name": "Magnetic Vector Potential A",
    #         "unit": "Wb",
    #         "symbol": "A",
    #         "norm": 1,
    #     },
    #     "magnetic flux density": {
    #         "name": "Magnetic Flux Density B",
    #         "unit": "T",
    #         "symbol": "B",
    #         "norm": 1,
    #     },
    #     "magnetic field strength": {
    #         "name": "Magnetic Field H",
    #         "unit": "A/m",
    #         "symbol": "H",
    #         "norm": 1,
    #     },
    #     "current density": {
    #         "name": "Current Density J",
    #         "unit": "A/mm2",
    #         "symbol": "J",
    #         "norm": 1,
    #     }
    # }
    store_dict = {
        "magnetic flux density e": {
            "name": "Magnetic Flux Density B",
            "unit": "T",
            "symbol": "B",
            "norm": 1,
        },
        "magnetic vector potential e": {
            "name": "Magnetic Vector Potential A",
            "unit": "Wb",
            "symbol": "A",
            "norm": 1,
        },
        "magnetic field strength e": {
            "name": "Magnetic Field H",
            "unit": "A/m",
            "symbol": "H",
            "norm": 1,
        },
        "current density e": {
            "name": "Current Density J",
            "unit": "A/mm2",
            "symbol": "J",
            "norm": 1,
        },
    }
    comp_ext = ["x", "y", "z"]
    sol_dict = dict()
    # for key, value in pt_data.items():
    for key, value in cell_data.items():
        if key in store_dict:
            # siz = value.shape[1]
            siz = value[0].shape[1]
            if siz > 3:
                print("Some Message")
                siz = 3
            components = []
            comp_name = []
            values = np.append(value[0], value[1], axis=0)
            for i in range(siz):
                if siz == 1:
                    ext = ""
                else:
                    ext = comp_ext[i]

                data = DataTime(
                    name=store_dict[key]["name"] + ext,
                    unit=store_dict[key]["unit"],
                    symbol=store_dict[key]["symbol"] + ext,
                    axes=[Indices],
                    # values=value[:, i],
                    values=values[:, i],
                    normalizations={"ref": Norm_ref(ref=store_dict[key]["norm"])},
                )

                components.append(data)
                comp_name.append("comp_" + ext)

            if siz == 1:
                field = components[0]
                sol_dict[store_dict[key]["symbol"]] = SolutionData(
                    field=field,
                    # type_element="point",
                    type_element="triangle",
                    label=store_dict[key]["symbol"],
                )
            else:
                comps: dict[str, DataND] = {}
                for i in range(siz):
                    comps[comp_name[i]] = components[i]
                field = VectorField(
                    name=store_dict[key]["name"],
                    symbol=store_dict[key]["symbol"],
                    components=comps,
                )
                sol_dict[store_dict[key]["symbol"]] = SolutionVector(
                    field=field,
                    # type_element="point",
                    type_element="triangle",
                    label=store_dict[key]["symbol"],
                )

    meshsol.solution_dict = sol_dict
    output.mag.meshsolution = meshsol

    return True
