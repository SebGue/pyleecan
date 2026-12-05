"""Migration tool v1 -> v2 (tools/migration/pyleecan_migration)."""

import ast
import json
import sys
from pathlib import Path

import pytest

from tests.data import REPO_DIR

ROOT = REPO_DIR
sys.path.insert(0, str(ROOT / "tools" / "migration"))

from pyleecan_migration import __main__ as command  # noqa: E402
from pyleecan_migration.convert import (  # noqa: E402
    MigrationMap,
    convert_notebook,
    convert_source,
)

MAP = MigrationMap()


def convert(source):
    return convert_source(source, MAP)


@pytest.mark.parametrize(
    "source, expected",
    [
        # Imports
        (
            "from pyleecan.Classes.SlotW11 import SlotW11\n",
            "from pyleecan.slot import SlotW11\n",
        ),
        (
            "from SciDataTool import DataTime, Norm_ref\nNorm_ref(1)\n",
            "from pyleecan.scidatatool import DataTime, NormRef\nNormRef(ref=1)\n",
        ),
        (
            "from pyleecan.Functions.load import load as load_machine\n",
            "from pyleecan import load as load_machine\n",
        ),
        (
            "from pyleecan.Methods.Slot.Slot import SlotCheckError\n",
            "from pyleecan.errors import SlotCheckError\n",
        ),
        (
            "def f():\n    from pyleecan.Classes.Arc1 import Arc1\n    return Arc1()\n",
            "def f():\n    from pyleecan.geometry import Arc1\n    return Arc1()\n",
        ),
        (
            "from pyleecan.Classes.import_all import *\nslot = SlotW11(Zs=3)\n",
            "from pyleecan.slot import SlotW11\nslot = SlotW11(Zs=3)\n",
        ),
        (
            "from pyleecan.GUI.Tools.FloatEdit import FloatEdit\n",
            "from pyleecan.gui.widgets.float_edit import FloatEdit\n",
        ),
        # Library
        (
            "import os\nfrom pyleecan.definitions import DATA_DIR\n"
            "a = os.path.join(DATA_DIR, 'Machine', 'A.json')\n"
            'b = join(DATA_DIR, "Material")\nc = join(x, "Machine")\n',
            "from pyleecan import library_path\nimport os\n"
            "from pyleecan.definitions import DATA_DIR\n"
            "a = library_path('machine', 'A.json')\n"
            'b = join(DATA_DIR, "material")\nc = join(x, "Machine")\n',
        ),
        # Constructors
        (
            "from pyleecan.Classes.Segment import Segment\ns = Segment(0, 1j)  # line\n",
            "from pyleecan.geometry import Segment\ns = Segment(begin=0, end=1j)  # line\n",
        ),
        (
            "from pyleecan.Classes.Segment import Segment\ns = Segment(init_dict=d)\n",
            "from pyleecan import load\nfrom pyleecan.geometry import Segment\ns = load(d)\n",
        ),
        (
            "from pyleecan.Classes.Lamination import Lamination\n"
            "s = Lamination(init_dict=m.rotor.as_dict())\n",
            "from pyleecan.machine import Lamination\n"
            "s = Lamination.from_object(m.rotor)\n",
        ),
        (
            "from pyleecan.Classes.Simu1 import Simu1\n"
            "simu = Simu1()\nother = simu.copy()\nhole = lam.hole[0].copy()\n",
            "from pyleecan.simulation import Simu1\n"
            "simu = Simu1()\nother = simu.model_copy(deep=True)\n"
            "hole = lam.hole[0].model_copy(deep=True)\n",
        ),
        # Functions that are methods
        (
            "from pyleecan.Functions.Winding.reverse_wind_mat import reverse_wind_mat\n"
            "w = reverse_wind_mat(m)\n",
            "from pyleecan.machine import Winding\nw = Winding.reverse_wind_mat(m)\n",
        ),
        (
            "from pyleecan.Functions.MeshSolution.get_area import get_area\nx = 1\n"
            "a = get_area(sol.mesh, label)\n",
            "x = 1\na = sol.mesh.get_area(label)\n",
        ),
        (  # The object is not the first argument
            "from pyleecan.Functions.FEMM.draw_FEMM_lamination import "
            "draw_FEMM_lamination\n"
            "draw_FEMM_lamination(a, b, c, femm)\n",
            "femm.draw_lamination(a, b, c)\n",
        ),
        (
            "from pyleecan.Functions.Electrical.dqh_transformation import n2dqh_DataTime\n"
            "d = n2dqh_DataTime(data, phase_dir=1)\n",
            "from pyleecan.scidatatool import DataTime\n"
            "d = DataTime.n2dqh(data, phase_dir=1)\n",
        ),
        # Containers
        (
            "import pyleecan\ns = machine.stator.slot.comp_surface()\n",
            "import pyleecan\ns = machine.stator.slot.comp_surface(lam=machine.stator)\n",
        ),
        (
            "import pyleecan\ns = lam.hole[0].comp_surface()\n",
            "import pyleecan\ns = lam.hole[0].comp_surface(lam=lam)\n",
        ),
        (
            "import pyleecan\na, z = m.rotor.skew.comp_pattern()\n",
            "import pyleecan\na, z = m.rotor.skew.comp_pattern(lam=m.rotor, machine=m)\n",
        ),
        (
            "from pyleecan.Classes.Slot import Slot\ns = Slot.comp_surface(lam.slot, Ndisc=3)\n",
            "from pyleecan.slot import Slot\ns = Slot.comp_surface(lam.slot, Ndisc=3, lam=lam)\n",
        ),
        # Strings
        (
            'p = "pyleecan.Functions.load.load"\n',
            'p = "pyleecan.load"\n',
        ),
        # needed of the drafts of v2 (removed)
        (
            "from pyleecan._core.check import needed\n"
            "import pyleecan\n"
            'w = needed(lam.winding, "winding").needed_conductor()\n'
            'x = needed(needed(lam.slot, "slot").W0, "W0") + needed(a + b, "sum")\n'
            "p, op = lam.needed_pole_pair_number(), out.elec.needed_OP()\n",
            "import pyleecan\n"
            "w = lam.winding.conductor\n"
            "x = lam.slot.W0 + (a + b)\n"
            "p, op = lam.get_pole_pair_number(), out.elec.OP\n",
        ),
        (
            "from pyleecan._core.check import needed, check_var\n"
            'def f(lam):\n    return needed(lam.slot,\n                  "slot")\n',
            "from pyleecan._core.check import check_var\n"
            "def f(lam):\n    return lam.slot\n",
        ),
        # Structural model renamed mechanics: the field of a known simulation
        (
            "from pyleecan.Classes.Simu1 import Simu1\n"
            "simu = Simu1(name='a', struct=None)\nsimu.struct = None\n",
            "from pyleecan.simulation import Simu1\n"
            "simu = Simu1(name='a', mech=None)\nsimu.mech = None\n",
        ),
        # Nothing to do
        (
            "import numpy as np\nx = np.array([1])\n",
            "import numpy as np\nx = np.array([1])\n",
        ),
    ],
)
def test_convert(source, expected):
    converted, report = convert(source)
    assert converted == expected
    assert report.todo == []
    assert convert(expected)[0] == expected  # A second run changes nothing


@pytest.mark.parametrize(
    "source, kind",
    [
        (
            "from pyleecan.Classes.SlotW11 import SlotW11\nlam = SlotW11().parent\n",
            "parent",
        ),
        (
            "from pyleecan.Classes.SlotW11 import SlotW11\ns = SlotW11()\ns.comp_surface()\n",
            "container",
        ),
        ("import pyleecan\ndef f(slot):\n    return slot.comp_surface()\n", "maybe"),
        ("from pyleecan.Functions.copy import copy\n", "removed"),
        # Removed or renamed during v1 (before 1.5.2): what replaced them
        ("from pyleecan.Classes.PointMat import PointMat\n", "removed"),
        ("from pyleecan.Classes.WindingDW1L import WindingDW1L\n", "removed"),
        ("from pyleecan.Classes.FluxLinkFEMM import FluxLinkFEMM\n", "removed"),
        ("from pyleecan.Functions.Plot.plot_A_2D import plot_A_2D\n", "removed"),
        ("from pyleecan.Classes.Unknown import Unknown\n", "import"),
        ("from pyleecan.Classes.Arc1 import Arc1\na = Arc1(*args)\n", "constructor"),
        ("import pyleecan\nload('old.pkl')\n", "file"),
        ("import pyleecan.Classes.Arc1\n", "import"),
        # Structural model: StressElmer in a Mechanics; struct of an unknown object
        ("from pyleecan.Classes.StructElmer import StructElmer\ns = StructElmer()\n", "constructor"),
        ("import pyleecan\nprint(out.struct.meshsolution)\n", "attribute"),
    ],
)
def test_reported(source, kind):
    converted, report = convert(source)
    assert kind in {item["kind"] for item in report.todo}
    ast.parse(converted)


def test_reported_file():
    """What to do with a .pkl or .h5 file named in the code."""
    report = convert("import pyleecan\nload('a.pkl')\nload('b.h5')\n")[1]
    messages = [item["message"] for item in report.todo]
    assert messages[0] == "a.pkl: does not load in v2: save it again as .json with v1"
    assert messages[1] == "b.h5: convert it (pyleecan-migrate files) and load the .json"


def test_notebook():
    notebook = {
        "cells": [
            {"cell_type": "markdown", "source": ["# Title"]},
            {
                "cell_type": "code",
                "source": [
                    "%matplotlib inline\n",
                    "from pyleecan.Functions.load import load",
                ],
            },
            {"cell_type": "code", "source": ["m.stator.slot.comp_surface()"]},
        ]
    }
    text, _ = convert_notebook(json.dumps(notebook), MAP)
    cells = json.loads(text)["cells"]
    assert cells[0] == notebook["cells"][0]
    assert (
        "".join(cells[1]["source"]) == "%matplotlib inline\nfrom pyleecan import load"
    )
    assert "".join(cells[2]["source"]) == "m.stator.slot.comp_surface(lam=m.stator)"


def test_command(tmp_path, capsys):
    path = tmp_path / "script.py"
    path.write_text("from pyleecan.Functions.load import load\n")
    assert command.main([str(tmp_path)]) == 0
    assert (
        path.read_text() == "from pyleecan.Functions.load import load\n"
    )  # Not written
    assert command.main([str(tmp_path), "--write"]) == 0
    assert path.read_text() == "from pyleecan import load\n"
    assert command.main(["--lookup", "pyleecan.Functions.load"]) == 0
    assert "pyleecan:load" in capsys.readouterr().out


def test_h5_file(tmp_path, capsys):
    """A file as v1 wrote it: texts in bytes, "NoneValue", lists item by item."""
    h5py = pytest.importorskip("h5py")
    import numpy as np

    from pyleecan import load

    path = tmp_path / "matrix.h5"
    with h5py.File(path, "w") as file:
        file["__class__"] = np.bytes_("DataTime")
        file["__version__"] = np.bytes_("pyleecan_1.5.2")
        file["name"] = np.bytes_("field")
        file["symbol"] = "NoneValue"
        file["values"] = np.where(np.arange(2000) % 7, 1.5, np.nan)
        axes = file.create_group("axes")
        axes.attrs["length_list"] = 1
        axis = axes.create_group("list_0")
        axis["__class__"] = np.bytes_("Data1D")
        axis["name"] = np.bytes_("time")
        axis["values"] = np.linspace(0, 1, 2000)
        axis["is_components"] = False
        file.create_group("normalizations")
    assert command.main(["files", str(tmp_path)]) == 0
    data = load((tmp_path / "matrix.json").as_posix())
    assert type(data).__name__ == "DataTime" and data.name == "field"
    expected = np.where(np.arange(2000) % 7, 1.5, np.nan)
    assert np.array_equal(data.values, expected, equal_nan=True)
    assert np.array_equal(data.axes[0].values, np.linspace(0, 1, 2000))
    assert data.axes[0].is_components is False
    assert command.main(["files", str(tmp_path)]) == 1  # Not overwritten


def test_diff_crlf(tmp_path, capsys):
    """A file with Windows line ends: one line of the diff per line."""
    source = b"from pyleecan.Functions.load import load\r\nx = 1\r\n"
    (tmp_path / "script.py").write_bytes(source)
    assert command.main([str(tmp_path), "--diff"]) == 0
    out = capsys.readouterr().out
    assert (
        "-from pyleecan.Functions.load import load\n+from pyleecan import load\n" in out
    )
    assert "\r" not in out
