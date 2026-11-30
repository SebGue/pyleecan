"""Content of the wheel, dependencies."""

import os
import shutil
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path, PurePosixPath

import pytest

from pyleecan.utils.optional_module import OptionalModule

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


def test_classes_without_the_extras():
    """The extras are not needed to import the classes, nor by ClassInfo."""
    code = """
import sys

BLOCKED = {"gmsh", "sklearn", "deap", "pymoo", "smt", "black", "h5py", "cloudpickle"}


class Finder:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in BLOCKED:
            raise ModuleNotFoundError(f"No module named {name!r}", name=name)


sys.meta_path.insert(0, Finder())
from pyleecan._core.class_info import ClassInfo

assert len(ClassInfo().get_dict()) > 250
import pyleecan.interfaces.gmsh.gmsh_pyleecan as module

try:
    module.gmsh.initialize()
except ImportError as error:
    assert "pip install pyleecan[gmsh]" in str(error)
else:
    raise AssertionError
"""
    env = dict(os.environ, MPLBACKEND="Agg")
    subprocess.run([sys.executable, "-c", code], env=env, check=True)


def test_extras():
    extras = PROJECT["project"]["optional-dependencies"]
    assert set(extras) == {"all", "gmsh", "omp", "optimization"}
    others = {item for name in extras if name != "all" for item in extras[name]}
    assert set(extras["all"]) == others


def test_optional_module():
    math = OptionalModule("math", "x")
    assert math.sqrt(4) == 2
    missing = OptionalModule("not_a_module", "x")
    with pytest.raises(ImportError, match=r"pip install pyleecan\[x\]"):
        missing.run()


def test_version():
    import pyleecan

    assert pyleecan.__version__ == PROJECT["project"]["version"]
