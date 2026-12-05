from os.path import join

import pytest

try:
    from pyleecan.interfaces.gmsh.gmsh_pyleecan import gmsh_pyleecan
except ImportError:
    gmsh_pyleecan = ImportError

from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.slot.slot_w10 import SlotW10


@pytest.mark.gmsh
def test_slot_10(tmp_path):
    """Check generation of the 3D mesh of Slot 10 with gmsh."""
    if isinstance(gmsh_pyleecan, ImportError):
        raise ImportError("Fail to import gen_3D_mesh (gmsh package missing)")

    # SetUp
    stator = LamSlotWind(
        Rint=0.1325,
        Rext=0.2,
        Nrvd=0,
        L1=0.35,
        Kf1=0.95,
        is_internal=False,
        is_stator=True,
    )

    stator.slot = SlotW10(
        Zs=36, H0=1e-3, H1=1.5e-3, H2=30e-3, W0=12e-3, W1=14e-3, W2=12e-3
    )
    gmsh_pyleecan.gen_3D_mesh(
        lamination=stator,
        save_path=join(tmp_path, "Lamination.msh"),
        mesh_size=5e-3,
        Nlayer=20,
        display=False,
        # Not the sizes of the gmsh options of the user (~/.gmsh-options)
        options={"Mesh.MeshSizeMin": 5e-3, "Mesh.MeshSizeMax": 5e-3},
    )
