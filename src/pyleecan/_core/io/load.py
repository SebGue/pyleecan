"""Loading functions (``from pyleecan import load, load_machine, load_material``)."""

from __future__ import annotations

import os
from typing import TYPE_CHECKING, overload

from pyleecan._core.equality import differences
from pyleecan._core.errors import LoadMissingFolderError
from pyleecan._core.io.loader import Loader

if TYPE_CHECKING:
    from pyleecan._core.io.machine_names import (
        MachineIPMSMName,
        MachineLSPMName,
        MachineSCIMName,
        MachineSIPMSMName,
        MachineSyRMName,
        MachineWRSMName,
    )
    from pyleecan.machine.machine import Machine
    from pyleecan.machine.machine_ipmsm import MachineIPMSM
    from pyleecan.machine.machine_lspm import MachineLSPM
    from pyleecan.machine.machine_scim import MachineSCIM
    from pyleecan.machine.machine_sipmsm import MachineSIPMSM
    from pyleecan.machine.machine_syrm import MachineSyRM
    from pyleecan.machine.machine_wrsm import MachineWRSM
    from pyleecan.material.material import Material

# Matlib Keys
LIB_KEY = "RefMatLib"
"""Key of the materials of the library in the dict of load_machine_materials"""
MACH_KEY = "MachineMatLib"
"""Key of the materials of the machine, not in the library, in the dict of load_machine_materials"""
PATH_KEY = "MATLIB_PATH"
"""Key of the folder of the material library in the dict of load_machine_materials"""


def load(source: str | dict):
    """Load a pyleecan object.

    Parameters
    ----------
    source: str or dict
        Path of a .json file (of a folder, for an object saved in folder mode), or the data
        of an object (content of a file)

    Returns
    -------
    obj : object
        Loaded object
    """
    return Loader.load(source)


def library_files(folder: str) -> dict[str, str]:
    """Files of the library of pyleecan, in all the subfolders.

    Parameters
    ----------
    folder : str
        "machine" (subfolders by type: "ipmsm", "scim"...) or "material" (by kind:
        "lamination", "magnet"...)

    Returns
    -------
    paths : dict
        {name of the file without .json: path}
    """
    from pyleecan.definitions import DATA_DIR

    paths = {}
    for dirpath, dirnames, filenames in os.walk(os.path.join(DATA_DIR, folder)):
        dirnames.sort()
        for file_name in sorted(filenames):
            if file_name.endswith(".json"):
                path = os.path.join(dirpath, file_name).replace("\\", "/")
                paths[file_name[:-5]] = path
    return paths


def library_path(folder: str, name: str) -> str:
    """Path of a file of the library of pyleecan, whatever its subfolder.

    Parameters
    ----------
    folder : str
        "machine" or "material"
    name : str
        Name of the file, with or without .json ("Toyota_Prius")

    Returns
    -------
    path : str
        Path of the file
    """
    paths = library_files(folder)
    name = name.removesuffix(".json")
    if name not in paths:
        raise ValueError(
            f"No {folder} {name!r} in the library of pyleecan: {', '.join(sorted(paths))}"
        )
    return paths[name]


def _load_from_library(folder: str, name: str):
    """Load an object of the library of pyleecan."""
    return load(library_path(folder, name))


# The class of a machine of the library from its name, for the editors and ty
# (machine_names.py: tools/library/write_machine_names.py)
@overload
def load_machine(name: MachineIPMSMName) -> MachineIPMSM: ...
@overload
def load_machine(name: MachineLSPMName) -> MachineLSPM: ...
@overload
def load_machine(name: MachineSCIMName) -> MachineSCIM: ...
@overload
def load_machine(name: MachineSIPMSMName) -> MachineSIPMSM: ...
@overload
def load_machine(name: MachineSyRMName) -> MachineSyRM: ...
@overload
def load_machine(name: MachineWRSMName) -> MachineWRSM: ...
@overload
def load_machine(name: str) -> Machine: ...
def load_machine(name: str) -> Machine:
    """Load a machine of the library of pyleecan.

    Parameters
    ----------
    name : str
        Name of the machine ("Toyota_Prius"); another machine: ``load(path)``

    Returns
    -------
    machine : Machine
        Loaded machine
    """
    return _load_from_library("machine", name)


def load_material(name: str) -> Material:
    """Load a material of the library of pyleecan.

    Parameters
    ----------
    name : str
        Name of the material ("Copper1"); another material: ``load(path)``

    Returns
    -------
    material : Material
        Loaded material
    """
    return _load_from_library("material", name)


def load_list(file_path: str) -> list:
    """Load a list of pyleecan objects."""
    return Loader.load_collection(file_path, list)


def load_dict(file_path: str) -> dict:
    """Load a dict of pyleecan objects."""
    return Loader.load_collection(file_path, dict)


def load_matlib_folder(matlib_path: str) -> list:
    """Load all the Material json file from a folder and subfolder.

    Parameters
    ----------
    matlib_path: str
        path to the file to load

    Returns
    -------
    material_list: list
        List of Material object from the Library
    """

    from pyleecan.material.material import Material

    # Check that the dir exist
    if not os.path.isdir(matlib_path):
        raise LoadMissingFolderError(
            "The following given path doesn't lead to a directory: " + matlib_path
        )

    # Get and Read all the file to create a list dictionary : variable name <=> value
    material_list = []
    for dirpath, dirnames, filenames in os.walk(matlib_path):
        # os.walk order is filesystem dependent (sorted on NTFS, not on APFS or
        # ext4): sort so the material list is the same on every platform
        dirnames.sort()
        for file_name in sorted(filenames):
            # For all json file in the folder and subfolder
            if file_name.endswith(".json"):
                file_path = os.path.join(dirpath, file_name).replace("\\", "/")
                try:
                    mat = load(file_path)
                    # Update the object property
                    mat.name = os.path.splitext(file_name)[0]
                    mat.path = file_path
                    # Keep only the materials
                    if isinstance(mat, Material):
                        material_list.append(mat)
                except Exception:
                    print("When loading matlib, unable to load file: " + file_path)
    return material_list


def load_machine_materials(material_dict: dict, machine: Machine) -> None:
    """Add the material from a machine that are different from the library one.

    Parameters
    ----------
    material_dict: dict
        Materials dictionary (library + machine)
    machine : Machine
        Machine object to use the materials from
    """
    # Remove previous machine materials
    material_dict[MACH_KEY] = []
    # Get machine materials (assume unique by name)
    mach_mat_dict = machine.get_material_dict()
    mach_mat_list = list(mach_mat_dict.values())

    # Compare material with matlib (ignores name and path)
    mat_lib_name = [mat.name for mat in material_dict[LIB_KEY]]
    name_list = []  # Machine materials name
    for mach_mat in mach_mat_list:
        if mach_mat.name in mat_lib_name:
            # Machine material have a matching name in Library
            lib_mat = material_dict[LIB_KEY][mat_lib_name.index(mach_mat.name)]
            if differences(mach_mat, lib_mat, ignore=["self.name", "self.path"]):
                # Machine material is different from library one : rename + add to list
                mach_mat.name = mach_mat.name + "_old"
                if mach_mat.name not in name_list:
                    material_dict[MACH_KEY].append(mach_mat)
                    name_list.append(mach_mat.name)
        elif mach_mat.name not in name_list:  # Machine material not in Library
            material_dict[MACH_KEY].append(mach_mat)
            name_list.append(mach_mat.name)


def load_matlib(
    matlib_path: str | None = None,
    machine: Machine | None = None,
    is_library: bool = False,
) -> dict:
    """Load the Material library and the machine materials.

    Parameters
    ----------
    matlib_path: str
        path to the Matlib folder to load
    machine : Machine
        Machine object to use the materials from
    is_library : bool
        True to add the materials of the pyleecan library (a material of the folder
        replaces the one of the library having its name)

    Returns
    -------
    material_dict: dict
        Materials dictionary (library + machine)
    """
    materials = [] if matlib_path is None else load_matlib_folder(matlib_path)
    if is_library:
        from pyleecan.definitions import DATA_DIR

        names = {material.name for material in materials}
        materials += [
            material
            for material in load_matlib_folder(os.path.join(DATA_DIR, "material"))
            if material.name not in names
        ]
        materials.sort(key=lambda material: material.name)
    material_dict = {LIB_KEY: materials, MACH_KEY: [], PATH_KEY: matlib_path}
    if machine is not None:
        load_machine_materials(material_dict, machine)
    return material_dict
