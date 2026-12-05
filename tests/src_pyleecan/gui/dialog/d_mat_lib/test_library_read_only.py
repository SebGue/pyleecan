"""The GUI does not write in the library of pyleecan."""

from pathlib import Path
from unittest import mock

import pytest
from PySide6.QtWidgets import QApplication, QMessageBox

from pyleecan import library_path
from pyleecan._core.config.user_files import is_library_file
from pyleecan._core.io.load import LIB_KEY, load, load_matlib
from pyleecan.definitions import DATA_DIR
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import DMatLib

LIBRARY = Path(DATA_DIR)


@pytest.fixture(scope="module", autouse=True)
def application():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def library():
    """Content of the library, checked at the end of the test."""
    before = {path: path.read_bytes() for path in LIBRARY.rglob("*.json")}
    yield
    assert {path: path.read_bytes() for path in LIBRARY.rglob("*.json")} == before


@pytest.fixture
def widget(tmp_path, library):
    material_dict = load_matlib(tmp_path.as_posix(), is_library=True)
    return DMatLib(material_dict=material_dict)


def select(widget, name):
    names = [mat.name for mat in widget.material_dict[LIB_KEY]]
    widget.select_current_material(index=names.index(name), is_lib_mat=True)


def test_edited_material_saved_for_the_user(widget, tmp_path):
    select(widget, "Copper1")
    material, _, _ = widget.get_current_material()
    assert is_library_file(material.path)
    material.desc = "edited"
    widget.save_material()
    assert load((tmp_path / "Copper1.json").as_posix()).desc == "edited"
    # Next start: the one of the user
    reloaded = load_matlib(tmp_path.as_posix(), is_library=True)[LIB_KEY]
    assert [mat.desc for mat in reloaded if mat.name == "Copper1"] == ["edited"]


def test_copy_saved_for_the_user(widget, tmp_path):
    select(widget, "Copper1")
    widget.new_material(is_copy=True)
    assert [path.name for path in tmp_path.iterdir()] == ["Copper1_copy.json"]


def test_library_material_not_deleted(widget):
    select(widget, "Copper1")
    with (
        mock.patch.object(QMessageBox, "critical") as critical,
        mock.patch.object(QMessageBox, "question", return_value=QMessageBox.Yes),
    ):
        widget.delete_material()
    critical.assert_called_once()


def test_machine_not_saved_in_the_library(tmp_path, library):
    machine = load(library_path("machine", "Toyota_Prius"))
    widget = DMachineSetup(machine=machine, machine_path=tmp_path.as_posix())
    assert widget.get_load_dir() == (LIBRARY / "machine").as_posix()  # Nothing saved
    path = library_path("machine", "Toyota_Prius")
    module = "pyleecan.gui.dialog.d_machine_setup.d_machine_setup"
    with (
        mock.patch(f"{module}.QFileDialog.getSaveFileName", return_value=(path, "")),
        mock.patch(f"{module}.log_error") as error,
    ):
        assert widget.s_save() is False
    error.assert_called_once()
    path = (tmp_path / "Prius.json").as_posix()
    with mock.patch(f"{module}.QFileDialog.getSaveFileName", return_value=(path, "")):
        assert widget.s_save()
    assert Path(path).is_file()
    assert widget.get_load_dir() == tmp_path.as_posix()
