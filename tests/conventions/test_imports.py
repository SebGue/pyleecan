"""Libraries which must not be loaded before they are used (time of the imports)."""

import subprocess
import sys

import pytest

HEAVY = {
    "PIL",
    "PySide6",
    "ezdxf",
    "gmsh",
    "imageio",
    "matplotlib",
    "meshio",
    "openpyxl",
    "pandas",
    "pyuff",
    "pyvista",
    "scipy",
    "sympy",
    "vtk",
    "vtkmodules",
}

USES = {
    "slot": "from pyleecan.slot import SlotW11; SlotW11",
    "machine": "from pyleecan import load_machine; load_machine('Toyota_Prius')",
    "simulation": "from pyleecan.simulation import InputCurrent, OPdq, Simu1\n"
    "from pyleecan.magnetics import MagFEMM\n"
    "from pyleecan.electrical import Electrical, EEC_PMSM\n"
    "from pyleecan.force import ForceMT\n"
    "from pyleecan.loss import Loss\n"
    "from pyleecan.optimization import OptiObjective\n"
    "from pyleecan.output import Output, XOutput\n"
    "Simu1(), MagFEMM(), EEC_PMSM(), ForceMT(), Output(), XOutput()",
}


@pytest.mark.parametrize("use", USES)
def test_light_import(use):
    code = f"{USES[use]}\nimport sys; print(*sys.modules)"
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert HEAVY & set(result.stdout.split()) == set()


def test_light_gui():
    """The libraries of some actions of the GUI (DXF, Excel, equations)."""
    code = "import pyleecan.gui.dialog.d_machine_setup.d_machine_setup\n"
    code += "import sys; print(*sys.modules)"
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    unused = {"ezdxf", "openpyxl", "pandas", "pyvista", "scipy", "sympy", "vtk"}
    assert unused & set(result.stdout.split()) == set()
