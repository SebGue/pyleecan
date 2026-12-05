"""Content of the wheel, dependencies."""

import os
import shutil
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path, PurePosixPath

import pytest

from pyleecan._core.optional_module import OptionalModule

ROOT = Path(__file__).resolve().parents[2]
PROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def wheel(tmp_path_factory):
    """Names of the files of the wheel."""
    uv = shutil.which("uv")
    if uv is None:
        pytest.skip("uv is needed")
    folder = tmp_path_factory.mktemp("wheel")
    command = [uv, "build", "-q", "--wheel", "-o", str(folder), str(ROOT)]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode and "fetch" in result.stderr:
        pytest.skip("uv_build can't be downloaded")
    assert result.returncode == 0, result.stderr
    (path,) = folder.glob("*.whl")
    assert path.stat().st_size < 25e6
    with zipfile.ZipFile(path) as file:
        names = file.namelist()
        return [PurePosixPath(name) for name in names if not name.endswith("/")]


def test_package_files(wheel):
    """Every file git has in the package, except the sources of the compiled ones."""
    command = ["git", "ls-files", "src/pyleecan"]
    result = subprocess.run(
        command, cwd=ROOT, capture_output=True, text=True, check=False
    )
    if result.returncode:
        pytest.skip("not a git repository")
    tracked = {
        PurePosixPath(*PurePosixPath(line).parts[1:])
        for line in result.stdout.splitlines()
    }
    images = PurePosixPath("pyleecan/gui/resources/images")
    expected = {
        path
        for path in tracked
        if path.suffix not in (".ui", ".qrc") and images not in path.parents
    }
    packed = {path for path in wheel if path.parts[0] == "pyleecan"}
    assert packed - tracked == set()
    # A new file of the package is in the wheel before git has it
    assert expected - packed == set()


def test_license(wheel):
    assert any(
        path.name == "LICENSE" and "dist-info" in path.parts[0] for path in wheel
    )


EXTRA_MODULES = {
    "PySide6": "gui",
    "deap": "optimization",
    "femm": "femm",
    "gmsh": "gmsh",
    "imageio": "gif",
    "meshio": "mesh",
    "openpyxl": "excel",
    "pymoo": "optimization",
    "pyuff": "mesh",
    "pyvista": "mesh",
    "sklearn": "omp",
    "smt": "optimization",
    "sympy": "motorcad",
    "vtkmodules": "mesh",
    "xlrd": "excel",
}
"""{module of an optional dependency: extra which installs it}"""

NEEDING_EXTRAS = {
    "pyleecan._vendor.swat_em._qtcharts": "PySide6",
    "pyleecan._vendor.swat_em.plots": "PySide6",
    "pyleecan.interfaces.femm.femm5_handler": "femm",
    "pyleecan.interfaces.femm.femm_handler": "femm",
    "pyleecan.interfaces.femm.femm_pyleecan": "femm",
    "pyleecan.interfaces.femm.handlers": "femm",
    "pyleecan.interfaces.pyvista.pv_plotter_pyleecan": "pyvista",
}
"""{module: optional module it imports} (and pyleecan.gui: PySide6, pyleecan._vendor.smoot: pymoo)"""


def test_modules_without_the_extras():
    """Without the extras every module imports but the GUI, FEMM and PyVista ones, whose error names the extra."""
    code = f"""
import importlib
import sys
from pathlib import Path

BLOCKED = {set(EXTRA_MODULES) | {"vtk", "h5py", "cloudpickle", "black"}!r}
EXTRA_MODULES = {EXTRA_MODULES!r}
NEEDING_EXTRAS = {NEEDING_EXTRAS!r}


class Finder:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in BLOCKED:
            raise ModuleNotFoundError(f"No module named {{name!r}}", name=name)


sys.meta_path.insert(0, Finder())
import pyleecan

root = Path(pyleecan.__file__).parent
for path in sorted(root.rglob("*.py")):
    name = ".".join(("pyleecan", *path.relative_to(root).with_suffix("").parts))
    name = name.removesuffix(".__init__")
    if name.startswith("pyleecan.gui"):
        module = "PySide6"
    elif name.startswith("pyleecan._vendor.smoot"):
        module = "pymoo"
    else:
        module = NEEDING_EXTRAS.get(name)
    try:
        importlib.import_module(name)
    except ImportError as error:
        assert module is not None, f"{{name}}: {{error}}"
        if not name.startswith("pyleecan._vendor"):
            extra = EXTRA_MODULES[module]
            assert f"pip install pyleecan[{{extra}}]" in str(error), f"{{name}}: {{error}}"
    else:
        vendored = name.startswith("pyleecan._vendor.smoot")  # Some modules only
        assert module is None or vendored, f"{{name}} imported without {{module}}"

from pyleecan._core.class_info import ClassInfo

assert len(ClassInfo().get_dict()) > 250
from pyleecan._core import lazy_modules
from pyleecan.interfaces.gmsh import gmsh_pyleecan

for module, extra in ((lazy_modules.pv, "mesh"), (lazy_modules.sympy, "motorcad"), (gmsh_pyleecan.gmsh, "gmsh")):
    try:
        module.anything
    except ImportError as error:
        assert f"pip install pyleecan[{{extra}}]" in str(error), error
    else:
        raise AssertionError(module)
"""
    env = dict(os.environ, MPLBACKEND="Agg")
    result = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr[-3000:]


def test_extras():
    extras = PROJECT["project"]["optional-dependencies"]
    assert set(extras) == {
        "all",
        "excel",
        "femm",
        "gif",
        "gmsh",
        "gui",
        "mesh",
        "motorcad",
        "omp",
        "optimization",
    }
    others = {item for name in extras if name != "all" for item in extras[name]}
    assert set(extras["all"]) == others


def test_excel_without_its_extra(tmp_path, monkeypatch):
    """The Excel input names its extra when the reader of pandas is missing."""
    from pyleecan._core import optional_module
    from pyleecan.import_data.import_matrix_xls import ImportMatrixXls

    path = tmp_path / "matrix.xlsx"
    path.write_bytes(b"")

    def import_module(name):
        raise ModuleNotFoundError(f"No module named {name!r}", name=name)

    monkeypatch.setattr(optional_module, "import_module", import_module)
    with pytest.raises(
        ImportError, match=r"openpyxl is needed: pip install pyleecan\[excel\]"
    ):
        ImportMatrixXls(file_path=str(path)).get_data()


def test_optional_module():
    math = OptionalModule("math", "x")
    assert math.sqrt(4) == 2
    missing = OptionalModule("not_a_module", "x")
    with pytest.raises(ImportError, match=r"pip install pyleecan\[x\]"):
        missing.run()


def test_metadata():
    """What PyPI shows: the links, the typing (py.typed is shipped), the systems of the CI."""
    project = PROJECT["project"]
    assert set(project["urls"]) == {
        "Repository",
        "Issues",
        "Documentation",
        "Changelog",
    }
    assert (ROOT / "src" / "pyleecan" / "py.typed").exists()
    assert "Typing :: Typed" in project["classifiers"]
    versions = {
        item.rsplit(" ", 1)[-1]
        for item in project["classifiers"]
        if item.startswith("Programming Language :: Python :: 3.")
    }
    assert versions == {"3.11", "3.12", "3.13", "3.14"}
    assert project["requires-python"] == ">=3.11"
    assert project["keywords"]


def test_citation():
    """CITATION.cff gives the version of the project (its schema: cffconvert in the CI)."""
    import re

    text = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    (version,) = re.findall(r'^version: "([^"]+)"$', text, re.MULTILINE)
    assert version == PROJECT["project"]["version"]


def test_ruff_version():
    """pre-commit runs the ruff of uv.lock, the one of the CI."""
    import re

    lock = tomllib.loads((ROOT / "uv.lock").read_text(encoding="utf-8"))
    (locked,) = [item["version"] for item in lock["package"] if item["name"] == "ruff"]
    config = (ROOT / ".pre-commit-config.yaml").read_text(encoding="utf-8")
    (rev,) = re.findall(r"ruff-pre-commit\s+rev: v(\S+)", config)
    assert rev == locked


def test_version():
    import pyleecan

    assert pyleecan.__version__ == PROJECT["project"]["version"]
