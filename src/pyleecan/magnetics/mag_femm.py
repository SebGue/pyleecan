from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from multiprocessing import cpu_count
from shutil import copyfile
from typing import TYPE_CHECKING, Any

import numpy as np
from pydantic import Field

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan.interfaces.femm import FEMM_GROUPS
from pyleecan.magnetics.magnetics import Magnetics
from pyleecan.mesh.element_mat import ElementMat
from pyleecan.mesh.fpgn_tri import FPGNTri
from pyleecan.mesh.mesh_mat import MeshMat
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.mesh.node_mat import NodeMat
from pyleecan.mesh.ref_triangle3 import RefTriangle3
from pyleecan.mesh.scalar_product_l2 import ScalarProductL2
from pyleecan.mesh.solution_data import SolutionData
from pyleecan.mesh.solution_vector import SolutionVector
from pyleecan.output.out_mag_femm import OutMagFEMM
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.machine.dxf_import import DXFImport
from pyleecan.machine.utils.labels import STATOR_LAB

if TYPE_CHECKING:
    from pyleecan.interfaces.femm.femm_pyleecan import femm_pyleecan
    from pyleecan.mesh.solution import Solution
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data import Data
    from pyleecan.simulation.simulation import Simulation

    # B, H, mu (elements), A (nodes), mesh, groups, A (elements): None without mesh solution
    FEMMResults = tuple[
        np.ndarray | None,
        np.ndarray | None,
        np.ndarray | None,
        np.ndarray | None,
        MeshMat | None,
        dict | None,
        np.ndarray | None,
    ]
    """B, H (Nt, Nelem, 3), mu (Nt, Nelem), A of the nodes (Nt, Nnode), mesh, groups, A of the elements (Nt, Nelem): None without mesh solution"""


class MagFEMM(Magnetics):
    """Magnetic module: Finite Element model with FEMM

    Attributes
    ----------
    Kmesh_fineness : float
        global coefficient to adjust mesh fineness in FEMM (1 : default , > 1 : finner , < 1 : less fine)
        Default: 1
    Kgeo_fineness : float
        global coefficient to adjust geometry fineness in FEMM (1 : default , > 1 : finner , < 1 : less fine)
        Default: 1
    type_calc_leakage : int
        0 no leakage calculation /  1 calculation using single slot
        Default: 0; Minimum: 0; Maximum: 1
    file_name : str or None
        Name of the file to save the FEMM model
        Default: ""
    FEMM_dict_enforced : dict or None
        To enforce user-defined values for FEMM main parameters
        Default: {}
    is_save_meshsolution_as_file : bool
        To save FEA and mesh as h5 files to save memory
        Default: False
    is_sliding_band : bool
        False to desactivate the sliding band
        Default: True
    transform_list : list
        List of dictionary to apply transformation on the machine surfaces. Key: label (to select the surface), type (rotate or translate), value (alpha or delta)
        Default: []
    rotor_dxf : DXFImport or None
        To use a dxf version of the rotor instead of build_geometry
        Default: None
    stator_dxf : DXFImport or None
        To use a dxf version of the rotor instead of build_geometry
        Default: None
    import_file : str or None
        To import an existing femm file
        Default: None
    is_close_femm : bool
        To close femm automatically after the simulation
        Default: True
    is_show_window : bool
        True to start FEMM with its window (to follow the drawing and the solving), else without
        Default: False
    nb_worker : int
        To run FEMM in parallel (the parallelization is on the time loop)
        Default: 1
    Rag_enforced : float or None
        To enforce a different radius value for air-gap outputs
        Unit: m; Default: None
    is_set_previous : bool
        True set previous .ans result file in current .fem to use it as initialization and speed up calculation time
        Default: True
    is_fast_draw : bool
        True to use the symetry of the lamination to draw the machine faster
        Default: True
    is_calc_torque_energy : bool
        True to calculate torque from integration of energy derivate over rotor elements
        Default: True
    """

    Kmesh_fineness: float = 1
    """global coefficient to adjust mesh fineness in FEMM (1 : default , > 1 : finner , < 1 : less fine)"""
    Kgeo_fineness: float = 1
    """global coefficient to adjust geometry fineness in FEMM (1 : default , > 1 : finner , < 1 : less fine)"""
    type_calc_leakage: int = Field(default=0, ge=0, le=1)
    """0 no leakage calculation /  1 calculation using single slot """
    file_name: str | None = ""
    """Name of the file to save the FEMM model"""
    FEMM_dict_enforced: dict[str, Any] = Field(default_factory=dict)
    """To enforce user-defined values for FEMM main parameters """
    is_save_meshsolution_as_file: bool = False
    """To save FEA and mesh as h5 files to save memory"""
    is_sliding_band: bool = True
    """False to desactivate the sliding band"""
    transform_list: list[Any] = Field(default_factory=list)
    """List of dictionary to apply transformation on the machine surfaces. Key: label (to select the surface), type (rotate or translate), value (alpha or delta)"""
    rotor_dxf: DXFImport | None = None
    """To use a dxf version of the rotor instead of build_geometry"""
    stator_dxf: DXFImport | None = None
    """To use a dxf version of the rotor instead of build_geometry"""
    import_file: str | None = None
    """To import an existing femm file"""
    is_close_femm: bool = True
    """To close femm automatically after the simulation"""
    is_show_window: bool = False
    """True to start FEMM with its window (to follow the drawing and the solving), else without"""
    nb_worker: int = 1
    """To run FEMM in parallel (the parallelization is on the time loop)"""
    Rag_enforced: float | None = Field(default=None, json_schema_extra={"unit": "m"})
    """To enforce a different radius value for air-gap outputs"""
    is_set_previous: bool = True
    """True set previous .ans result file in current .fem to use it as initialization and speed up calculation time"""
    is_fast_draw: bool = True
    """True to use the symetry of the lamination to draw the machine faster"""
    is_calc_torque_energy: bool = True
    """True to calculate torque from integration of energy derivate over rotor elements"""

    def build_meshsolution(
        self,
        out_dict: dict,
        axes_dict: dict[str, Data],
        B_elem: np.ndarray,
        H_elem: np.ndarray,
        mu_elem: np.ndarray,
        A_node: np.ndarray,
        meshFEMM,
        groups: dict,
        A_elem: np.ndarray,
        *,
        simu: Simulation,
    ) -> None:
        """Build meshsolution dict from FEMM results.
        The meshsolution dict contains meshsolution for stator and rotor frame with their respective time periodicity.

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        out_dict: dict
            Dict containing the magnetic quantities resulting from FEMM calculations
        axes_dict: {Data}
            Dict of axes used for magnetic calculation
        B_elem: ndarray
            3D Magnetic flux density for each element (Nelem, 3) [T]
        H_elem : ndarray
            3D Magnetic field for each element (Nelem, 3) [A/m]
        mu_elem : ndarray
            Magnetic relative permeability for each element (Nelem,1) []
        A_node : ndarray
            Magnetic Vector Potential for each node (Nnode,1) []
        meshFEMM: MeshMat
            Object containing magnetic mesh
        groups: dict
            Dict whose values are group label and values are array of indices of related elements
        A_elem : ndarray
            Magnetic Vector Potential for each elem (Nelem,1) []
        simu : Simulation
            Simulation holding the model

        """

        machine = simu.machine

        # Get the angular symmetry factor
        sym, is_antiper_a = axes_dict["angle"].get_periodicity()

        # Separate stator and rotor elements
        list_elem_R = []
        list_elem_S = []
        for name, ind in list(groups.items()):
            if "stator" in name:
                list_elem_S.extend(ind)
            elif "rotor" in name:
                list_elem_R.extend(ind)
            elif "airgap" in name:
                if self.Rag_enforced is not None:
                    # Take enforced value
                    Rag = self.Rag_enforced
                else:
                    Rag = machine.comp_Rgap_mec()
                # Separate airgap belonging to rotor and airgap belonging to stator
                elem_ag_coords = meshFEMM.get_element_coordinate(element_indices=ind)[
                    "triangle"
                ]
                elem_ag_centers = np.mean(elem_ag_coords, axis=1)
                elem_ag_dist = elem_ag_centers[:, 0] ** 2 + elem_ag_centers[:, 1] ** 2
                if machine.rotor.is_internal:
                    is_elem_ag_R = elem_ag_dist < Rag**2
                else:
                    is_elem_ag_R = elem_ag_dist > Rag**2
                list_elem_ag_R = np.array(ind)[is_elem_ag_R].tolist()
                list_elem_ag_S = np.array(ind)[~is_elem_ag_R].tolist()
                if len(list_elem_ag_R) > 0:
                    list_elem_R.extend(list_elem_ag_R)
                    groups[name + "_R"] = list_elem_ag_R
                if len(list_elem_ag_S) > 0:
                    list_elem_S.extend(list_elem_ag_S)
                    groups[name + "_S"] = list_elem_ag_S
        list_elem_R = np.unique(list_elem_R).tolist()
        list_elem_S = np.unique(list_elem_S).tolist()

        # Define axes
        meshFEMM.sym = sym
        meshFEMM.is_antiper_a = is_antiper_a

        Indice_Element = Data1D(
            name="indice",
            values=np.array(meshFEMM.element_dict["triangle"].indice),
            is_components=True,
            is_overlay=False,
        )

        Indice_Element_R = Data1D(
            name="indice",
            values=list_elem_R,
            is_components=True,
            is_overlay=False,
        )
        if "time_R" in axes_dict:
            time_R = axes_dict["time_R"].model_copy(deep=True)
        else:
            time_R = axes_dict["time"].model_copy(deep=True)
        axis_list_R = [time_R, Indice_Element_R]

        Indice_Element_S = Data1D(
            name="indice",
            values=list_elem_S,
            is_components=True,
            is_overlay=False,
        )
        if "time_S" in axes_dict:
            time_S = axes_dict["time_S"].model_copy(deep=True)
        else:
            time_S = axes_dict["time"].model_copy(deep=True)
        axis_list = [time_S, Indice_Element_S]

        # Store element values in stator frame
        # Reduce mesh quantities to original number of time steps
        Nt_S = time_S.get_length(is_smallestperiod=True)
        B_sol = SolutionVector.build_solution_vector(
            field=B_elem[:Nt_S, list_elem_S, None, :],  # quick fix for slice issue
            axis_list=axis_list,
            name="Magnetic Flux Density",
            symbol="B",
            unit="T",
        )
        Ae_sol = SolutionData.build_solution_data(
            field=A_elem[:Nt_S, list_elem_S, None],
            axis_list=axis_list,
            name="Magnetic Potential Vector (per element)",
            symbol="A_z^{element}",
            unit="Wb/m",
        )

        # Store element values in rotor frame
        B_sol_R = SolutionVector.build_solution_vector(
            field=B_elem[:, list_elem_R, None, :],  # quick fix for slice issue
            axis_list=axis_list_R,
            name="Magnetic Flux Density",
            symbol="B",
            unit="T",
        )
        Ae_sol_R = SolutionData.build_solution_data(
            field=A_elem[:, list_elem_R, None],
            axis_list=axis_list_R,
            name="Magnetic Potential Vector (per element)",
            symbol="A_z^{element}",
            unit="Wb/m",
        )

        if self.type_meshsolution == 1:
            # Only store element flux density B and element vector potential Ae

            # Build solution vector/data dicts
            solution_dict = {
                str(solution.label) + "_S": solution for solution in [B_sol, Ae_sol]
            }

            for solution in [B_sol_R, Ae_sol_R]:
                solution_dict[str(solution.label) + "_R"] = solution

        elif self.type_meshsolution == 0:
            Indice_Node = Data1D(
                name="indice",
                values=np.array(meshFEMM.node.indice),
                is_components=True,
                is_overlay=False,
            )

            H_sol = SolutionVector.build_solution_vector(
                field=H_elem[:Nt_S, list_elem_S, None, :],
                axis_list=axis_list,
                name="Magnetic Field",
                symbol="H",
                unit="A/m",
            )
            mu_sol = SolutionData.build_solution_data(
                field=mu_elem[:Nt_S, list_elem_S, None],
                axis_list=axis_list,
                name="Magnetic Permeability",
                symbol="\\mu",
                unit="H/m",
            )

            H_sol_R = SolutionVector.build_solution_vector(
                field=H_elem[:, list_elem_R, None, :],
                axis_list=axis_list_R,
                name="Magnetic Field",
                symbol="H",
                unit="A/m",
            )
            mu_sol_R = SolutionData.build_solution_data(
                field=mu_elem[:, list_elem_R, None],
                axis_list=axis_list_R,
                name="Magnetic Permeability",
                symbol="\\mu",
                unit="H/m",
            )

            # Store nodal MVP in all motor (separate rotor and stator values)
            elem_con = meshFEMM.element_dict["triangle"].connectivity
            indice_node_S = np.unique(elem_con[list_elem_S, :].flatten()).astype(int)
            indice_node_R = np.unique(elem_con[list_elem_R, :].flatten()).astype(int)

            Indice_Node_S = Data1D(
                name="indice", values=indice_node_S, is_components=True
            )
            Indice_Node_R = Data1D(
                name="indice", values=indice_node_R, is_components=True
            )

            axis_list_node_S = [time_S, Indice_Node_S]
            axis_list_node_R = [time_R, Indice_Node_R]

            An_sol_S = SolutionData.build_solution_data(
                field=A_node[:Nt_S, indice_node_S],
                axis_list=axis_list_node_S,
                name="Magnetic Potential Vector (nodal)",
                symbol="A_z",
                unit="Wb/m",
                type_element="node",
            )

            An_sol_R = SolutionData.build_solution_data(
                field=A_node[:, indice_node_R],
                axis_list=axis_list_node_R,
                name="Magnetic Potential Vector (nodal)",
                symbol="A_z",
                unit="Wb/m",
                type_element="node",
            )

            # Build solution vector dicts
            solution_dict = {
                str(solution.label) + "_S": solution
                for solution in [B_sol, H_sol, mu_sol, Ae_sol, An_sol_S]
            }

            for solution in [B_sol_R, H_sol_R, mu_sol_R, Ae_sol_R, An_sol_R]:
                solution_dict[str(solution.label) + "_R"] = solution

            # Store node indices axes in axes_dict
            axes_dict["indice_node"] = Indice_Node
            axes_dict["indice_node_S"] = Indice_Node_S
            axes_dict["indice_node_R"] = Indice_Node_R

        # Build meshsolutions dict for stator and rotor frame
        meshsolution = MeshSolution(
            label="FEMM 2D Magnetostatic",
            mesh=meshFEMM,
            solution_dict=solution_dict,
            dimension=2,
            group=groups,
        )

        # Store element indices axes in axes_dict
        axes_dict["indice_element"] = Indice_Element
        axes_dict["indice_element_S"] = Indice_Element_S
        axes_dict["indice_element_R"] = Indice_Element_R

        # Store meshsolution dict in out_dict
        out_dict["meshsolution"] = meshsolution

    def build_MS_sliced(
        self, MS_sliced, MS, axes_dict: dict[str, Data], Nslices, ii
    ) -> MeshSolution:
        """Build and solve FEMM model to calculate and store magnetic quantities

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        MS_sliced : MeshSolution
            Mesh solution of the previous slices
        MS : MeshSolution
            Mesh solution of the slice to add
        axes_dict: {Data}
            Dict of axes used for magnetic calculation
        Nslices : int
            Number of slices
        ii : int
            Index of the slice

        Returns
        -------
        out_dict: dict
            Dict containing the following quantities:
                Br : ndarray
                    Airgap radial flux density (Nt,Na) [T]
                Bt : ndarray
                    Airgap tangential flux density (Nt,Na) [T]
                Tem : ndarray
                    Electromagnetic torque over time (Nt,) [Nm]
                Phi_wind_stator : ndarray
                    Stator winding flux (qs,Nt) [Wb]
                Phi_wind : dict
                    Dict of winding fluxlinkage with respect to Machine.get_lam_list_label (qs,Nt) [Wb]
                meshsolution: MeshSolution
                    MeshSolution object containing magnetic quantities B, H, mu for each time step
        """

        solution_dict: dict[str, Solution] = {}

        for key, solution in MS_sliced.items():
            # Define axis
            name, _ = solution.get_axes_list()

            if hasattr(solution.field, "components"):
                comp_x = solution.field.components["comp_x"]
                field_x = comp_x.values
                comp_y = solution.field.components["comp_y"]
                field_y = comp_y.values
                field = np.concatenate(
                    (field_x[..., None], field_y[..., None]), axis=-1
                )

                axes_list = comp_x.axes

                new_solution = MS[key]
                new_comp_x = new_solution.field.components["comp_x"]
                new_field_x = new_comp_x.values
                new_comp_y = new_solution.field.components["comp_y"]
                new_field_y = new_comp_y.values
                new_field = np.concatenate(
                    (new_field_x[..., None], new_field_y[..., None]), axis=-1
                )
            else:
                data = solution.field
                axes_list = data.axes
                field = data.values

                new_solution = MS[key]
                new_field = new_solution.field.values

            if "z" in name:
                axis_slice = axes_list[2].model_copy(deep=True)
                axis_slice.values = np.append(axis_slice.values, ii)
                new_field = np.concatenate((field, new_field[:, :, None]), axis=2)
            else:
                axis_slice = Data1D(name="z", values=[ii - 1, ii])
                new_field = np.concatenate(
                    (field[:, :, None], new_field[:, :, None]), axis=2
                )

            if ii == Nslices:
                axis_slice = axes_dict["z"]

            new_axis_list = [axes_list[0], axes_list[1], axis_slice]

            if hasattr(solution.field, "components"):
                new_sol = SolutionVector.build_solution_vector(
                    field=new_field,
                    axis_list=new_axis_list,
                    name=comp_x.name,
                    symbol=solution.field.symbol,
                    unit=comp_x.unit,
                    type_element=solution.type_element,
                )
            else:
                new_sol = SolutionData.build_solution_data(
                    field=new_field,
                    axis_list=new_axis_list,
                    name=data.name,
                    symbol=data.symbol,
                    unit=data.unit,
                    type_element=solution.type_element,
                )

            solution_dict[key] = new_sol

        MS_sliced_new = MeshSolution(
            solution_dict=solution_dict,
            label=MS_sliced.label,
            mesh=MS_sliced.mesh,
            group=MS_sliced.group,
            dimension=2,
        )

        return MS_sliced_new

    def comp_flux_airgap(
        self, femm, angle: np.ndarray, Rag: float, save_path: str, id_worker: int
    ) -> tuple[np.ndarray, np.ndarray]:
        """Flux density in the air gap, from the solution of FEMM (one time step)

        With a sliding band, all the points are read together in the middle of the air gap
        (one call to FEMM); else each point at the radius Rag.

        Parameters
        ----------
        femm: femm_pyleecan
            Object to handle FEMM, with a solution
        angle: ndarray
            Angles of the points [rad]
        Rag: float
            Radius of the points without sliding band [m]
        save_path: str
            Folder of the temporary files (FEMM 4.2)
        id_worker : int
            Worker index, for the names of the files

        Returns
        -------
        Br, Bt: ndarray, ndarray
            Radial and circumferential flux density [T]
        """
        if self.is_sliding_band:
            base = os.path.join(save_path, "airgap" + str(id_worker))
            values = femm.read_airgap_flux("bc_ag2", angle * 180 / np.pi, base)
            return values[:, 0], values[:, 1]
        Br, Bt = np.zeros(angle.size), np.zeros(angle.size)
        for jj, alpha in enumerate(angle):
            Bx, By = femm.handler.mo_getb(Rag * np.cos(alpha), Rag * np.sin(alpha))[:2]
            Br[jj] = Bx * np.cos(alpha) + By * np.sin(alpha)
            Bt[jj] = -Bx * np.sin(alpha) + By * np.cos(alpha)
        return Br, Bt

    def get_mesh_results(
        self,
        femm: femm_pyleecan,
        FEMM_dict,
        save_path: str,
        j_t0: int,
        id_worker: int = 0,
        is_get_mesh: bool = False,
    ) -> tuple[
        MeshMat | None,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        dict | None,
        np.ndarray,
    ]:
        """Load the mesh data and solution data. FEMM must be working and a simulation must have been solved.

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        femm : FEMMHandler
            client to send command to a FEMM instance
        FEMM_dict : dict
            Parameters of the FEMM model
        save_path: str
            Full path to folder in which to save results
        j_t0 : int
            time step index
        id_worker : int
            worker index
        is_get_mesh : bool
            True to load and create the mesh or not

        Returns
        -------
        mesh: MeshMat
            Object containing magnetic mesh
        B : ndarray
                3D Magnetic flux density for each element (Nelem, 3) [T]
        H : ndarray
            3D Magnetic field for each element (Nelem, 3) [A/m]
        mu : ndarray
            Magnetic relative permeability for each element (Nelem,1) []
        A : ndarray
            Magnetic Vector Potential for each node (Nnode,1) []
        groups: dict
            Dict whose values are group label and values are array of indices of related elements
        A_elem : ndarray
            Magnetic Vector Potential for each elem (Nelem,1) []

        """

        # Temporary files (FEMM 4.2)
        base = os.path.join(save_path, "mesh" + str(id_worker))
        results_nodes, listElem0, results = femm.read_mesh_solution(base)

        # Save MeshMat for only 1 time step with sliding band
        if is_get_mesh:
            NbNd = len(results_nodes)
            NbElem = len(listElem0)

            # Node list
            listNd = np.zeros(shape=(NbNd, 3))
            listNd[:, 0] = results_nodes[:, 0]
            listNd[:, 1] = results_nodes[:, 1]

            # Element list
            # listElem = np.zeros(shape=(NbElem, 3))
            listElem = listElem0[:, 0:3] - 1

            mesh = MeshMat()
            mesh.element_dict["triangle"] = ElementMat(
                connectivity=listElem,
                nb_element=NbElem,
                nb_node_per_element=3,
                indice=np.linspace(0, NbElem - 1, NbElem, dtype=int),
            )
            mesh.element_dict["triangle"].ref_element = RefTriangle3(epsilon=1e-9)
            mesh.element_dict["triangle"].gauss_point = FPGNTri(nb_gauss_point=1)
            mesh.element_dict["triangle"].scalar_product = ScalarProductL2()

            mesh.node = NodeMat(
                coordinate=listNd[:, 0:2],
                nb_node=NbNd,
                indice=np.linspace(0, NbNd - 1, NbNd, dtype=int),
            )
            # get all groups that are in the FEMM model
            groups = {}
            triangle_indices = np.arange(NbElem, dtype=int)
            for grp, val in FEMM_dict["groups"].items():
                if grp != "lam_group_list":
                    idx = FEMM_GROUPS[grp]["ID"]
                    name = FEMM_GROUPS[grp]["name"]
                    if isinstance(val, list):
                        # Create a sub group for each index of the list, e.g for magnets
                        ind = np.array([], dtype=int)
                        for ii, id_i in enumerate(val):
                            name_i = name + "_" + str(ii)
                            ind_i = np.where(listElem0[:, 6] == id_i)[0]
                            if ind_i.size > 0:
                                # Store the list of indices for the ith subgroup
                                groups[name_i] = triangle_indices[ind_i].tolist()
                                # Concatenate all sub groups to keep the main group of rotor magnets
                                ind = np.concatenate((ind, ind_i))
                    else:
                        # Create a group with all elements og group indice idx
                        ind = np.where(listElem0[:, 6] == idx)[0]

                    if ind.size > 0:
                        groups[name] = triangle_indices[ind].tolist()
        else:
            mesh = None
            groups = None

        B = results[:, 0:2]
        H = results[:, 2:4]
        mu = results[:, 4]
        A_elem = results[:, 5]
        A = results_nodes[:, 2]

        return mesh, B, H, mu, A, groups, A_elem

    def get_path_save(self, output: Output) -> str:
        """Return the path to save the FEMM simulation

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object

            Returns
        -------
        save_path: str
            Path to save the FEMM simulation

        """
        path_res = output.get_path_result()

        save_dir = os.path.join(path_res, "Femm")
        if not os.path.exists(save_dir):
            os.makedirs(save_dir)

        return save_dir

    def get_path_save_fem(self, output: Output) -> str:
        """Return the path to save the FEMM simulation

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object

            Returns
        -------
        save_path: str
            Path to save the .fem file

        """
        save_dir = self.get_path_save(output)

        if self.file_name not in [None, ""]:
            if self.file_name[-4:] != ".fem":
                file_name = self.file_name + ".fem"
            else:
                file_name = self.file_name
        elif output.simu.machine.name not in [None, ""]:
            file_name = output.simu.machine.name + "_model.fem"
        elif output.simu.name not in [None, ""]:
            file_name = output.simu.name + "_model.fem"
        else:  # Default name
            file_name = "FEMM_simulation.fem"

        return os.path.join(save_dir, file_name)

    def solve_slice(
        self, output: Output, axes_dict: dict[str, Data], Is_val=None, Ir_val=None
    ) -> dict:
        """Build and solve the FEMM model of a slice: magnetic quantities of all the time steps

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object
        axes_dict: {Data}
            Dict of axes used for magnetic calculation
        Is_val : ndarray, optional
            Stator currents (qs, Nt) [A]
        Ir_val : ndarray, optional
            Rotor currents (qs, Nt) [A]

        Returns
        -------
        out_dict: dict
            Dict containing the following quantities:
                Br : ndarray
                    Airgap radial flux density (Nt,Na) [T]
                Bt : ndarray
                    Airgap tangential flux density (Nt,Na) [T]
                Tem : ndarray
                    Electromagnetic torque over time (Nt,) [Nm]
                Phi_wind_stator : ndarray
                    Stator winding flux (qs,Nt) [Wb]
                Phi_wind : dict
                    Dict of winding fluxlinkage with respect to Machine.get_lam_list_label (qs,Nt) [Wb]
                meshsolution: MeshSolution
                    MeshSolution object containing magnetic quantities B, H, mu for each time step
        """

        # Local import: circular import with the class module
        from pyleecan.interfaces.femm.femm_pyleecan import femm_pyleecan

        logger = get_logger(self)

        # Init output
        out_dict = {}
        if output.mag.internal is None:
            output.mag.internal = OutMagFEMM()

        # Get time and angular axes
        Angle = axes_dict["angle"]
        Time = axes_dict["time"]

        # Set the angular symmetry factor according to the machine and check if it is anti-periodic
        sym, is_antiper_a = Angle.get_periodicity()

        # Import angular vector from Data object
        angle = Angle.get_values(
            is_oneperiod=self.is_periodicity_a,
            is_antiperiod=is_antiper_a and self.is_periodicity_a,
        )
        Na = angle.size

        # Check if the time axis is anti-periodic
        _, is_antiper_t = Time.get_periodicity()

        # Number of time steps
        time = Time.get_values(
            is_oneperiod=self.is_periodicity_t,
            is_antiperiod=is_antiper_t and self.is_periodicity_t,
        )
        Nt = time.size

        # Get rotor angular position
        angle_rotor = output.get_angle_rotor()[0:Nt]

        # Setup the FEMM simulation
        # Geometry building and assigning property in FEMM
        # Instanciate a new FEMM
        femm = femm_pyleecan()
        output.mag.internal.handler_list.append(femm)
        if self.import_file is None:
            path_femm = self.get_path_save_fem(output)
            logger.debug("Drawing machine in FEMM at " + path_femm)
            FEMM_dict = femm.draw_machine(
                output,
                is_mmfr=self.is_mmfr,
                is_mmfs=self.is_mmfs,
                sym=sym,
                is_antiper=is_antiper_a,
                type_calc_leakage=self.type_calc_leakage,
                is_remove_ventS=self.is_remove_ventS,
                is_remove_ventR=self.is_remove_ventR,
                is_remove_slotS=self.is_remove_slotS,
                is_remove_slotR=self.is_remove_slotR,
                type_BH_stator=self.type_BH_stator,
                type_BH_rotor=self.type_BH_rotor,
                kgeo_fineness=self.Kgeo_fineness,
                kmesh_fineness=self.Kmesh_fineness,
                user_FEMM_dict=self.FEMM_dict_enforced,
                path_save=path_femm,
                is_sliding_band=self.is_sliding_band,
                transform_list=self.transform_list,
                rotor_dxf=self.rotor_dxf,
                stator_dxf=self.stator_dxf,
                is_fast_draw=self.is_fast_draw,
                T_mag=self.T_mag,
                is_show_window=self.is_show_window,
            )
        else:
            logger.debug("Reusing the FEMM file: " + self.import_file)
            if output.mag.internal.FEMM_dict is not None:
                FEMM_dict = output.mag.internal.FEMM_dict
            else:
                FEMM_dict = self.FEMM_dict_enforced

        # Init flux arrays in out_dict
        out_dict["B_{rad}"] = np.zeros((Nt, Na))
        out_dict["B_{circ}"] = np.zeros((Nt, Na))
        if self.is_calc_torque_energy:
            # Init torque array in out_dict
            out_dict["Tem"] = np.zeros(Nt)
        # Init lamination winding flux list of arrays in out_dict
        machine = output.simu.machine
        out_dict["Phi_wind"] = {}
        axes_dict_elec = output.elec.axes_dict
        if axes_dict_elec is None:
            raise FieldMissingError(
                "OutElec.axes_dict is None: the electrical axes are not computed"
            )
        for label in machine.get_lam_list_label():
            if "phase_" + label in axes_dict_elec:
                qs = axes_dict_elec["phase_" + label].get_length(is_smallestperiod=True)
                out_dict["Phi_wind"][label] = np.zeros((Nt, qs))
        # delete 'Phi_wind' if empty
        if len(out_dict["Phi_wind"]) == 0:
            out_dict.pop("Phi_wind")

        # Solve the time steps (one or several workers) and store the results in out_dict
        B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem = (
            self.solve_timesteps(
                femm,
                output,
                out_dict,
                FEMM_dict=FEMM_dict,
                sym=sym,
                Nt=Nt,
                angle=angle,
                Is=Is_val,
                Ir=Ir_val,
                angle_rotor=angle_rotor,
            )
        )

        # Shift to take into account stator position
        if self.angle_stator_shift != 0:
            roll_id = int(self.angle_stator_shift * Na / (2 * np.pi))
            for name in ("B_{rad}", "B_{circ}"):
                out_dict[name] = np.roll(out_dict[name], roll_id, axis=1)

        # Store FEMM_dict in to avoid drawing the machine several times
        output.mag.internal.FEMM_dict = FEMM_dict

        # Store stator winding flux
        if STATOR_LAB + "-0" in out_dict["Phi_wind"].keys():
            out_dict["Phi_wind_stator"] = out_dict["Phi_wind"][STATOR_LAB + "-0"]

        # Store mesh data & solution
        if self.is_get_meshsolution and B_elem is not None:
            if self.is_periodicity_t:
                # Reduce output quantities to original number of time steps
                Nt_S = axes_dict["time_S"].get_length(is_smallestperiod=True)
                quantity_list = [
                    "B_{rad}",
                    "B_{circ}",
                    "Phi_wind",
                    "Tem",
                    "Phi_wind_stator",
                ]
                for quantity in quantity_list:
                    if quantity in out_dict:
                        if quantity == "Phi_wind":
                            for key, val in out_dict[quantity].items():
                                out_dict[quantity][key] = val[:Nt_S, ...]
                        else:
                            out_dict[quantity] = out_dict[quantity][:Nt_S, ...]

            # self.build_meshsolution_dict(
            #     out_dict,
            #     axes_dict,
            #     B_elem,
            #     H_elem,
            #     mu_elem,
            #     A_node,
            #     meshFEMM,
            #     groups,
            #     A_elem,
            # )

            # Given with B_elem (FEMMResults)
            assert H_elem is not None and mu_elem is not None and A_node is not None
            assert groups is not None and A_elem is not None
            self.build_meshsolution(
                out_dict,
                axes_dict,
                B_elem,
                H_elem,
                mu_elem,
                A_node,
                meshFEMM,
                groups,
                A_elem,
                simu=output.simu,
            )

        return out_dict

    def solve_slices(
        self,
        output: Output,
        axes_dict: dict[str, Data],
        Is_val: np.ndarray | None,
        Ir_val: np.ndarray | None,
        *,
        shifts: list[tuple[float, float]],
        Nt: int,
    ) -> list[dict]:
        """Air gap flux of the slices after the first one, solved together when there are more
        workers than time steps (else one after the other, each on the workers)

        Each slice is solved by a copy of this object, with its angles, on a copy of the file
        of the first slice (FEMM writes its results next to the file).

        Parameters
        ----------
        output : Output
            Output of the simulation
        axes_dict : dict
            Axes of the simulation
        Is_val : ndarray or None
            Stator currents (qs, Nt) [A]
        Ir_val : ndarray or None
            Rotor currents (qr, Nt) [A]
        shifts : list
            (angle of the stator, angle of the rotor) of each slice [rad]
        Nt : int
            Number of time steps of each slice

        Returns
        -------
        out_dict_list : list
            out_dict of solve_slice for each slice
        """
        nb_worker = min(self.nb_worker, len(shifts))
        if self.nb_worker <= Nt or nb_worker < 2:
            return super().solve_slices(
                output, axes_dict, Is_val, Ir_val, shifts=shifts, Nt=Nt
            )
        logger = get_logger(self)
        logger.info(f"Solving slices 2 to {len(shifts) + 1} on {nb_worker} workers")
        path_fem = self.get_path_save_fem(output)
        fem_file = self.import_file or path_fem  # Drawn for the first slice
        files = [f"{path_fem[:-4]}_slice{ii + 2}.fem" for ii in range(len(shifts))]

        def solve(shift, file):
            """Air gap flux of one slice, its time steps one after the other"""
            angle_stator, angle_rotor = shift
            mag = self.model_copy(
                update={
                    "angle_stator_shift": angle_stator,
                    "angle_rotor_shift": angle_rotor,
                    "nb_worker": 1,
                    "import_file": file,
                    "is_close_femm": True,
                }
            )
            return mag.solve_slice(output, axes_dict, Is_val=Is_val, Ir_val=Ir_val)

        try:
            for file in files:
                copyfile(fem_file, file)
            with ThreadPoolExecutor(nb_worker) as pool:
                out_dict_list = list(pool.map(solve, shifts, files))
        finally:
            for file in files:
                for path in (file, file[:-4] + ".ans"):
                    try:
                        os.remove(path)
                    except FileNotFoundError:
                        pass
                    except OSError:
                        logger.warning("Could not remove file: " + path)
        # As after the slices solved one after the other
        self.angle_stator_shift, self.angle_rotor_shift = shifts[-1]
        return out_dict_list

    def solve_timestep(
        self, femm, ii: int, steps: _TimeSteps, id_worker: int, is_get_mesh: bool
    ) -> tuple[MeshMat | None, dict | None, list[np.ndarray]] | None:
        """Solve one time step, and store its air gap flux density, torque and winding flux

        Parameters
        ----------
        femm: femm_pyleecan
            Object to handle FEMM, the model open
        ii: int
            Index of the time step
        steps: _TimeSteps
            Values shared by the time steps
        id_worker : int
            Worker index, for the names of the files
        is_get_mesh : bool
            True to read the mesh too (first time step of a worker)

        Returns
        -------
        results : tuple or None
            mesh, groups of the elements, [B, H (Nelem, 2), mu (Nelem,), A_node (Nnode,),
            A_elem (Nelem,)]; None without mesh solution
        """
        out_dict, FEMM_dict = steps.out_dict, steps.FEMM_dict
        machine = steps.output.simu.machine
        # Rotor position and currents
        femm.update_simulation(
            FEMM_dict=FEMM_dict,
            is_sliding_band=self.is_sliding_band,
            is_internal_rotor=machine.rotor.is_internal,
            angle_rotor=steps.angle_rotor,
            Is=steps.Is,
            Ir=steps.Ir,
            ii=ii,
        )
        femm.handler.mi_analyze()
        femm.handler.mi_loadsolution()

        out_dict["B_{rad}"][ii, :], out_dict["B_{circ}"][ii, :] = self.comp_flux_airgap(
            femm, steps.angle, steps.Rag, steps.save_path, id_worker
        )
        if self.is_calc_torque_energy:
            label_rot = machine.rotor.get_label(machine=machine)
            rotor_groups = FEMM_dict["groups"]["lam_group_list"][label_rot]
            out_dict["Tem"][ii] = femm.comp_torque(
                rotor_groups=rotor_groups, sym=steps.sym
            )
        # TODO fix inconsistency for multi lam machines here
        for key, (qs, Npcp) in steps.windings.items():
            out_dict["Phi_wind"][key][ii, :] = femm.comp_Phi_wind(
                qs,
                Npcp,
                is_stator=machine.get_lam_by_label(key).is_stator,
                L1=machine.stator.L1,
                L2=machine.rotor.L1,
                sym=steps.sym,
            )

        if not self.is_get_meshsolution:
            return None
        mesh, B, H, mu, A_node, groups, A_elem = self.get_mesh_results(
            femm,
            FEMM_dict,
            steps.save_path,
            j_t0=ii,
            id_worker=id_worker,
            is_get_mesh=is_get_mesh,
        )
        return mesh, groups, [B, H, mu, A_node, A_elem]

    def solve_timesteps(
        self,
        femm,
        output: Output,
        out_dict: dict,
        FEMM_dict: dict,
        sym: int,
        Nt: int,
        angle: np.ndarray,
        Is: np.ndarray | None,
        Ir: np.ndarray | None,
        angle_rotor: np.ndarray,
    ) -> FEMMResults:
        """Solve the time steps of a slice on nb_worker workers, one worker being the usual case

        The worker 0 is femm, in this thread, on the drawn file (or the file given by the user).
        The others are new FEMM programs, in threads, each on a copy of the file: FEMM has its
        own process for each worker, Python waits for it. The copies are removed.

        Parameters
        ----------
        femm: femm_pyleecan
            Object to handle FEMM, the machine drawn (else import_file is opened)
        output: Output
            An Output object
        out_dict: dict
            Arrays to fill for each time step: B_{rad}, B_{circ} (Nt, Na), Tem (Nt,),
            Phi_wind {label: (Nt, qs)}
        FEMM_dict : dict
            Parameters of the FEMM model
        sym: int
            Spatial symmetry factor
        Nt: int
            Number of time steps
        angle: ndarray
            Angles of the air gap flux density [rad]
        Is : ndarray or None
            Stator currents (qs, Nt) [A]
        Ir : ndarray or None
            Rotor currents (qr, Nt) [A]
        angle_rotor: ndarray
            Rotor angular position (Nt,) [rad]

        Returns
        -------
        results : tuple
            B, H (Nt, Nelem, 3), mu, A_elem (Nt, Nelem), A_node (Nt, Nnode), mesh, groups of the
            elements; None without mesh solution
        """
        # Local import: circular import with the class module
        from pyleecan.interfaces.femm.femm_pyleecan import femm_pyleecan

        logger = get_logger(self)
        if output.mag.internal is None:
            raise FieldMissingError(
                "OutMag.internal is None: the FEMM handlers are stored in OutMagFEMM"
            )
        nb_worker = self.nb_worker
        if nb_worker > cpu_count():
            logger.warning(
                f"Parallelization is set on {nb_worker} threads while "
                f"your computer only has {cpu_count()}."
            )
        if nb_worker > Nt:
            logger.debug(
                f"{nb_worker} workers requested for {Nt} time steps. "
                f"Using {Nt} workers instead"
            )
            nb_worker = Nt
        steps = _TimeSteps.new(
            self, output, out_dict, FEMM_dict, sym, angle, Is, Ir, angle_rotor
        )

        # Each worker on its copy of the model: FEMM saves the model in its file when it
        # solves, the drawn file (or the one of the user) is reused by other simulations
        path_fem = self.get_path_save_fem(output)
        main_file = self.import_file or path_fem
        # In the folder of the results, named after the model (a slice: its own copy)
        name = os.path.basename(main_file)[:-4]
        folder = os.path.dirname(path_fem)
        files = [os.path.join(folder, f"{name}_{ii}.fem") for ii in range(nb_worker)]
        indices = np.array_split(np.arange(Nt), nb_worker)
        # Results of the last time step, to look at in FEMM
        result_ans = path_fem[:-4] + ".ans"

        window = 0 if self.is_show_window else 1  # openfemm(0): with its window

        def solve(id_worker):
            """Time steps of a worker"""
            last = result_ans if id_worker == nb_worker - 1 else None
            if id_worker == 0:
                if self.import_file is not None:
                    femm.handler.openfemm(window)
                femm.handler.opendocument(files[0])
                return self.solve_worker(femm, files[0], indices[0], steps, 0, last)
            # Created in the thread (needed by the COM interface of FEMM 4.2)
            femm_worker = femm_pyleecan()
            try:
                femm_worker.handler.openfemm(window)
                femm_worker.handler.opendocument(files[id_worker])
                return self.solve_worker(
                    femm_worker,
                    files[id_worker],
                    indices[id_worker],
                    steps,
                    id_worker,
                    last,
                )
            finally:
                femm_worker.handler.closefemm()

        try:
            for file in files:
                copyfile(main_file, file)
            with ThreadPoolExecutor(max(nb_worker - 1, 1)) as pool:
                others = [pool.submit(solve, ii) for ii in range(1, nb_worker)]
                first = solve(0)  # In this thread, where femm was created
                results = [first] + [future.result() for future in others]
        finally:
            for file in files:
                for path in (file, file[:-4] + ".ans", *_temp_files(file)):
                    try:
                        os.remove(path)
                    except FileNotFoundError:
                        pass
                    except OSError:
                        logger.warning("Could not remove file: " + path)
            if self.is_close_femm:
                femm.handler.closefemm()
                output.mag.internal.handler_list.remove(femm)

        out_dict["Rag"] = steps.Rag
        if not self.is_get_meshsolution:
            return None, None, None, None, None, None, None

        def join(index):
            return np.concatenate([res[index] for res in results], axis=0)

        _, _, _, _, meshFEMM, groups, _ = results[0]
        return join(0), join(1), join(2), join(3), meshFEMM, groups, join(6)

    def solve_worker(
        self,
        femm,
        file: str,
        indices: np.ndarray,
        steps: _TimeSteps,
        id_worker: int,
        result_ans: str | None = None,
    ) -> FEMMResults:
        """Solve some time steps with one FEMM program, the model of the file being open

        Without sliding band, each time step starts from the file, saved as a temporary one.

        Parameters
        ----------
        femm: femm_pyleecan
            Object to handle FEMM, the model of the file open
        file: str
            Path of the model
        indices: ndarray
            Indices of the time steps
        steps: _TimeSteps
            Values shared by the time steps
        id_worker : int
            Worker index (0: progress in the log), for the names of the files
        result_ans : str or None
            Path where the results of the last time step are moved (the worker which has it)

        Returns
        -------
        results : tuple
            B, H (Ns, Nelem, 3), mu, A_elem (Ns, Nelem), A_node (Ns, Nnode), mesh, groups of the
            elements for the Ns time steps; None without mesh solution
        """
        logger = get_logger(self)
        is_sliding_band = self.is_sliding_band
        ans_file = (os.path.splitext(file)[0] + ".ans").replace("\\", "/")
        ans_file = ans_file.replace("//", "/")
        if is_sliding_band and self.is_set_previous and os.path.isfile(ans_file):
            logger.debug("Delete existing result .ans file at: " + ans_file)
            os.remove(ans_file)
        if not is_sliding_band:
            filetemp_fem, ans_file = _temp_files(file)

        Nmess = 4  # Messages of progress in the log
        Nloop = len(indices)
        arrays = None
        mesh, groups = None, None
        for k, ii in enumerate(indices):
            if id_worker == 0 and Nloop > Nmess:
                if k in {round(k2 * Nloop / Nmess) for k2 in range(Nmess)}:
                    logger.info(f"Solving time steps: {int(100 * k / Nloop)}%")
            elif id_worker == 0 and k == 0:
                logger.info("Computing Airgap Flux in FEMM")

            if not is_sliding_band:
                if k > 0:
                    femm.handler.opendocument(file)
                femm.handler.mi_saveas(filetemp_fem)

            # Previous solution: faster non-linear iterations (sliding band)
            if is_sliding_band and self.is_set_previous and k > 0:
                if os.path.isfile(ans_file):
                    femm.handler.mi_setprevious(ans_file, 0)
                else:
                    logger.warning("Cannot reuse result .ans file: " + ans_file)
            else:
                femm.handler.mi_setprevious("", 0)

            results = self.solve_timestep(femm, int(ii), steps, id_worker, k == 0)

            if results is not None:
                meshi, groupsi, values = results
                if arrays is None:
                    mesh, groups = meshi, groupsi
                    arrays = [np.zeros((Nloop,) + value.shape) for value in values]
                for array, value in zip(arrays, values, strict=True):
                    array[k] = value

            if not is_sliding_band:
                femm.handler.mo_close()
                femm.handler.mi_close()

        if id_worker == 0 and Nloop > Nmess:
            logger.info("Solving time steps: 100%")
        if result_ans is not None and os.path.isfile(ans_file):
            os.replace(ans_file, result_ans)

        if arrays is None:
            return None, None, None, None, None, None, None
        B, H, mu, A_node, A_elem = arrays
        B3 = np.zeros(B.shape[:2] + (3,))
        H3 = np.zeros(H.shape[:2] + (3,))
        B3[..., :2], H3[..., :2] = B, H
        return B3, H3, mu, A_node, mesh, groups, A_elem


def _temp_files(file: str) -> tuple[str, str]:
    """Model and results of a time step without sliding band, next to a file of FEMM"""
    return file[:-4] + "_temp.fem", file[:-4] + "_temp.ans"


@dataclass
class _TimeSteps:
    """Values shared by the time steps of a slice (MagFEMM.solve_timesteps)"""

    output: Output
    """Output of the simulation"""
    out_dict: dict
    """Results to fill for each time step"""
    FEMM_dict: dict
    """Parameters of the FEMM model"""
    sym: int
    """Spatial symmetry factor"""
    angle: np.ndarray
    """Angles of the air gap flux density [rad]"""
    Is: np.ndarray | None
    """Stator currents (qs, Nt) [A], None without current"""
    Ir: np.ndarray | None
    """Rotor currents (qr, Nt) [A], None without current"""
    angle_rotor: np.ndarray
    """Rotor position with the shift of the slice (rotor - stator) [rad]"""
    Rag: float
    """Radius of the air gap flux density without sliding band [m]"""
    save_path: str
    """Folder of the temporary files"""
    windings: dict[str, tuple[int, int]]
    """{label of the lamination: (number of phases, parallel paths)}"""

    @classmethod
    def new(cls, mag, output, out_dict, FEMM_dict, sym, angle, Is, Ir, angle_rotor):
        """Values of a slice of a MagFEMM"""
        machine = output.simu.machine
        Rag = (
            mag.Rag_enforced
            if mag.Rag_enforced is not None
            else machine.comp_Rgap_mec()
        )
        windings = {
            key: (phi.shape[1], machine.get_lam_by_label(key).winding.Npcp)
            for key, phi in out_dict.get("Phi_wind", {}).items()
        }
        return cls(
            output=output,
            out_dict=out_dict,
            FEMM_dict=FEMM_dict,
            sym=sym,
            angle=angle,
            # No current: None (FEMM is not given zeros)
            Is=None if Is is not None and np.all(Is == 0) else Is,
            Ir=None if Ir is not None and np.all(Ir == 0) else Ir,
            angle_rotor=angle_rotor + mag.angle_rotor_shift - mag.angle_stator_shift,
            Rag=Rag,
            save_path=mag.get_path_save(output),
            windings=windings,
        )
