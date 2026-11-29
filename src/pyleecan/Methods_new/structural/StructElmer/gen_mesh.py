from ....classes_common.logger_context import get_logger
import os

from . import _execute, _get_BP_dict
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.output.output import Output


def gen_mesh(self, output: Output):
    """Initialize the FEA simulation model

    Parameters
    ----------
    self : StructElmer object

    output : Output
        Output object that contains the StructElmer simulation

    Return
    ------


    """
    # readability
    # Local import: circular import with the class module
    from ....Functions_pydantic.GMSH.gmsh_pyleecan import gmsh_pyleecan

    machine = output.simu.machine
    sym_r, is_antipert_r = machine.comp_periodicity_spatial()
    if sym_r is None:  # No periodicity
        sym_r = 1

    sym_r = sym_r * (1 + is_antipert_r)

    # get the save path and file names
    save_dir = self.get_path_save_fea(output)

    # draw initial gmsh model
    file_gmsh_geo = os.path.join(save_dir, "GMSH_Machine_Model.geo")

    gmsh_pyleecan.draw_GMSH(
        output=output,
        sym=sym_r,  # TODO is it possible to have to use draw_GMSH with sym_r > sym ?
        boundary_prop=_get_BP_dict(),
        is_lam_only_S=False,
        is_lam_only_R=False,
        is_sliding_band=False,
        user_mesh_dict=self.FEA_dict_enforced,
        path_save=file_gmsh_geo,
        is_set_labels=True,
    )

    # preprocess GMSH model to get rotor lamination and magnet and set boundary names
    lam_name = "lamination.msh"
    mag_name = "magnets.msh" if self.include_magnets else None

    names = {}
    _, _, names["Lamination"] = self.process_mesh(
        file_gmsh_geo,
        os.path.join(save_dir, lam_name),
        is_get_lam=True,
        is_get_magnet=False,
    )

    if self.include_magnets:
        _, _, names["Magnets"] = self.process_mesh(
            file_gmsh_geo,
            os.path.join(save_dir, mag_name),
            is_get_lam=False,
            is_get_magnet=True,
        )

    # convert to ElmerGrid mesh
    _gen_mesh(_execute, save_dir, "Mesh", lam_name, mag_name, get_logger(self))

    return names


def _gen_mesh(execute, cwd, out_name, lam_name, mag_name=None, logger=None):
    """Convert the mesh from GMSH format to ElmerGrid format

    Parameters
    ----------
    execute : callable
        Function executing an Elmer binary (StructElmer._execute)

    Returns
    -------
    True when the mesh is converted
    """
    # command line parameter to ElmerGrid
    parameter = []
    parameter.append("14 2")
    parameter.append(lam_name)
    if mag_name is not None:
        parameter.append("-in")
        parameter.append(mag_name)
        parameter.append("-unite")

    parameter.append("-out")
    parameter.append(out_name)
    parameter.append("-2d")
    parameter.append("-autoclean")
    parameter.append("-names")

    # execute ElmerGrid
    for info in execute("ElmerGrid", cwd, logger, parameter=parameter):
        print(info, end="")

    return True
