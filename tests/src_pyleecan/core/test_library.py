"""Machines and materials of the library of pyleecan."""

import re
from pathlib import Path

import pytest

import pyleecan
from pyleecan import library_path, load_machine, load_material
from pyleecan._core.io.load import library_files
from pyleecan.definitions import DATA_DIR
from pyleecan._core.errors import LoadWrongTypeError
from pyleecan.machine import Machine, MachineIPMSM, MachineSCIM
from pyleecan.material import Material


@pytest.mark.parametrize("path", sorted(Path(DATA_DIR, "machine").rglob("*.json")))
def test_machines(path):
    machine = load_machine(path.stem)
    assert isinstance(machine, Machine) and machine == pyleecan.load(path.as_posix())


@pytest.mark.parametrize("path", sorted(Path(DATA_DIR, "material").rglob("*.json")))
def test_materials(path):
    assert isinstance(load_material(path.stem), Material)


def test_unknown():
    with pytest.raises(ValueError, match="No machine 'toyota' .* Toyota_Prius"):
        load_machine("toyota")
    with pytest.raises(ValueError, match="No material '../machine/Benchmark'"):
        load_material("../machine/Benchmark")
    with pytest.raises(AttributeError, match="load_nothing"):
        pyleecan.load_nothing  # noqa: B018 (the access raises)


def test_no_path_of_an_author():
    """The files of the library do not hold folders of a computer."""
    for path in Path(DATA_DIR).rglob("*.json"):
        text = path.read_text(encoding="utf-8")
        assert re.search(r'"(?:[A-Za-z]:[/\\]|/home/|/Users/)', text) is None, path.name


@pytest.mark.parametrize("folder", ["machine", "material"])
def test_subfolders(folder):
    """Files in subfolders only (by type), each name once in the library."""
    paths = sorted(Path(DATA_DIR, folder).rglob("*.json"))
    assert not list(Path(DATA_DIR, folder).glob("*.json"))
    assert len({path.stem for path in paths}) == len(paths)
    assert sorted(library_files(folder)) == sorted(path.stem for path in paths)


def test_machine_folder_of_its_type():
    """library/machine/<class without "Machine", in lowercase>/<name>.json."""
    for name, path in library_files("machine").items():
        machine = load_machine(name)
        assert (
            Path(path).parent.name
            == type(machine).__name__.removeprefix("Machine").lower()
        )


def test_library_path():
    path = library_path("machine", "Toyota_Prius")
    assert path == library_path("machine", "Toyota_Prius.json")
    assert path.endswith("machine/ipmsm/Toyota_Prius.json")
    assert library_path("material", "M400-50A").endswith(
        "material/lamination/M400-50A.json"
    )
    with pytest.raises(ValueError, match="No machine 'Prius'"):
        library_path("machine", "Prius")


def test_load_machine_kind():
    """The class given is checked (its daughters too); another one is refused."""
    machine = load_machine("Toyota_Prius", MachineIPMSM)
    assert type(machine) is MachineIPMSM
    assert isinstance(load_machine("Toyota_Prius", Machine), MachineIPMSM)
    with pytest.raises(
        LoadWrongTypeError, match="MachineIPMSM is loaded, a MachineSCIM"
    ):
        load_machine("Toyota_Prius", MachineSCIM)
    with pytest.raises(LoadWrongTypeError, match="a Machine expected"):
        pyleecan.load(library_path("material", "Copper1"), Machine)
