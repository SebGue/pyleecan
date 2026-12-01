"""Machines and materials of the library of pyleecan."""

import re
from pathlib import Path

import pytest

import pyleecan
from pyleecan import load_machine, load_material
from pyleecan.definitions import DATA_DIR
from pyleecan.machine import Machine
from pyleecan.material import Material


@pytest.mark.parametrize("path", sorted(Path(DATA_DIR, "machine").glob("*.json")))
def test_machines(path):
    machine = load_machine(path.stem)
    assert isinstance(machine, Machine) and machine == pyleecan.load(path.as_posix())


@pytest.mark.parametrize("path", sorted(Path(DATA_DIR, "material").glob("*.json")))
def test_materials(path):
    assert isinstance(load_material(path.stem), Material)


def test_unknown():
    with pytest.raises(ValueError, match="No machine 'toyota' .* Toyota_Prius"):
        load_machine("toyota")
    with pytest.raises(ValueError, match="No material '../machine/Benchmark'"):
        load_material("../machine/Benchmark")
    with pytest.raises(AttributeError, match="load_nothing"):
        pyleecan.load_nothing


def test_no_path_of_an_author():
    """The files of the library do not hold folders of a computer"""
    for path in Path(DATA_DIR).rglob("*.json"):
        text = path.read_text(encoding="utf-8")
        assert re.search(r'"(?:[A-Za-z]:[/\\]|/home/|/Users/)', text) is None, path.name
