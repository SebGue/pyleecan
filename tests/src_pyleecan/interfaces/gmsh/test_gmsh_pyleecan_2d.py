import json
from os.path import join

import pytest

from pyleecan import load_machine
from pyleecan.magnetics.mag_elmer import MagElmer
from pyleecan.output.output import Output
from pyleecan.simulation.simu1 import Simu1
from pyleecan.slot.slot_m10 import SlotM10

try:
    from pyleecan.interfaces.gmsh.gmsh_pyleecan import gmsh_pyleecan
except ImportError:
    gmsh_pyleecan = ImportError

MagElmer_BP_dict = MagElmer._get_BP_dict()

mesh_dict = {
    "Lamination_Rotor_Bore_Radius_Ext": 180,
    "surface_line_0": 5,
    "surface_line_1": 10,
    "surface_line_2": 5,
    "surface_line_3": 5,
    "surface_line_4": 10,
    "surface_line_5": 5,
    "Lamination_Stator_Bore_Radius_Int": 10,
    "Lamination_Stator_Yoke_Side_Right": 30,
    "Lamination_Stator_Yoke_Side_Left": 30,
    "int_airgap_arc": 120,
    "int_sb_arc": 120,
    "ext_airgap_arc": 120,
    "ext_sb_arc": 120,
    "airbox_line_1": 10,
    "airbox_line_2": 10,
    "airbox_arc": 20,
}


@pytest.mark.gmsh
def test_gmsh_ipm(tmp_path):
    """Check generation of the 2D mesh with gmsh."""
    if isinstance(gmsh_pyleecan, ImportError):
        raise ImportError("Fail to import draw_GMSH (gmsh package missing)")

    # Import the machine from a script
    Toyota_Prius = load_machine("Toyota_Prius")
    Toyota_Prius.stator.slot.H1 = 1e-3
    # Plot the machine
    # im = Toyota_Prius.plot()

    # Create the Simulation
    mySimu = Simu1(name="test_gmsh_ipm", machine=Toyota_Prius)
    myResults = Output(simu=mySimu)

    gmsh_dict = gmsh_pyleecan.draw_GMSH(
        output=myResults,
        sym=8,
        boundary_prop=MagElmer_BP_dict,
        is_lam_only_S=False,
        is_lam_only_R=False,
        user_mesh_dict=mesh_dict,
        is_sliding_band=True,
        is_airbox=True,
        path_save=join(tmp_path, "GSMH_model_ipm.msh"),
    )

    with open(join(tmp_path, "test_gmsh_ipm.json"), "w", encoding="utf-8") as fw:
        json.dump(gmsh_dict, fw, default=encode_complex, indent=4)

    assert gmsh_dict  # The surfaces of the model


@pytest.mark.gmsh
def test_gmsh_spm(tmp_path):
    """Check generation of the 2D mesh with gmsh."""
    if isinstance(gmsh_pyleecan, ImportError):
        raise ImportError("Fail to import draw_GMSH (gmsh package missing)")

    # Import the machine from a script
    PMSM_A = load_machine("SPMSM_001")
    PMSM_A.rotor.slot = SlotM10(W1=15e-3, H1=3e-3, H0=0.0, W0=15e-3, Zs=8)

    # PMSM_A.plot()

    # Create the Simulation
    mySimu = Simu1(name="test_gmsh_spm", machine=PMSM_A)
    myResults = Output(simu=mySimu)
    mesh_dict["Lamination_Rotor_Bore_Radius_Ext"] = 20

    gmsh_dict = gmsh_pyleecan.draw_GMSH(
        output=myResults,
        sym=4,
        boundary_prop=MagElmer_BP_dict,
        is_lam_only_S=False,
        is_lam_only_R=False,
        user_mesh_dict=mesh_dict,
        is_sliding_band=True,
        is_airbox=True,
        path_save=join(tmp_path, "GSMH_model_spm.msh"),
    )

    with open(join(tmp_path, "test_gmsh_spm.json"), "w", encoding="utf-8") as fw:
        json.dump(gmsh_dict, fw, default=encode_complex, indent=4)

    assert gmsh_dict  # The surfaces of the model


@pytest.mark.gmsh
# @pytest.mark.SPMSM
def test_gmsh_benchmark(tmp_path):
    """Check generation of the 2D mesh with gmsh."""
    if isinstance(gmsh_pyleecan, ImportError):
        raise ImportError("Fail to import draw_GMSH (gmsh package missing)")

    # Import the machine from a script
    Benchmark = load_machine("Benchmark")
    # Benchmark.stator.slot.H1 = 1e-3
    # Plot the machine
    # im = Toyota_Prius.plot()

    # Create the Simulation
    mySimu = Simu1(name="test_gmsh_benchmark", machine=Benchmark)
    myResults = Output(simu=mySimu)

    gmsh_dict = gmsh_pyleecan.draw_GMSH(
        output=myResults,
        sym=1,
        boundary_prop=MagElmer_BP_dict,
        is_lam_only_S=False,
        is_lam_only_R=False,
        user_mesh_dict=mesh_dict,
        is_sliding_band=True,
        is_airbox=True,
        path_save=join(tmp_path, "GSMH_model_benchmark.geo"),
    )

    with open(join(tmp_path, "test_gmsh_ipm.json"), "w", encoding="utf-8") as fw:
        json.dump(gmsh_dict, fw, default=encode_complex, indent=4)

    assert gmsh_dict  # The surfaces of the model


def encode_complex(z):
    if isinstance(z, complex):
        return (z.real, z.imag)
