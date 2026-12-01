"""Folder of the user: its files are never deleted nor replaced by the library."""

import json
import os
import subprocess
import sys
from pathlib import Path
from shutil import copyfile

import pytest

import pyleecan.definitions as definitions
from pyleecan._core.config import paths
from pyleecan._core.io.load import LIB_KEY, load_matlib
from pyleecan.material import Material
from pyleecan._core.config.config import get_config_dict, save_config_dict
from pyleecan._core.config.user_files import (
    copy_user_files,
    init_user_dir,
    is_library_file,
)

LIBRARY = Path(definitions.DATA_DIR)


@pytest.fixture
def user_dir(tmp_path, monkeypatch):
    folder = tmp_path / "pyleecan"
    monkeypatch.setattr(paths, "USER_DIR", folder.as_posix())
    monkeypatch.setattr(paths, "CONF_PATH", (folder / "config.json").as_posix())
    return folder


def content(folder):
    return {
        path.relative_to(folder).as_posix(): path.read_bytes()
        for path in folder.rglob("*")
        if path.is_file()
    }


CHANGED = (
    "BMW_i3.json",
    "LSPM_001.json",
    "SPMSM_002.json",
    "Stellantis_IPMSM_test.json",
    "Stellantis_IPMSM_test_doubleV.json",
    "TESLA_S.json",
)
"""Files of the library which are not the ones of v1 any more"""


@pytest.fixture
def v1_dir(user_dir):
    """Folder of a user of v1: copies of the library, own and modified files."""
    for name, v1_name in (("machine", "Machine"), ("material", "Material")):
        (user_dir / v1_name).mkdir(parents=True)
        for path in (LIBRARY / name).glob("*.json"):
            if path.name in CHANGED:
                continue
            copyfile(path, user_dir / v1_name / path.name)
    (user_dir / "Machine" / "my_machine.json").write_text("{}")
    (user_dir / "Machine" / "project").mkdir()
    (user_dir / "Machine" / "project" / "other.json").write_text("{}")
    (user_dir / "Material" / "Copper1.json").write_text('{"modified": 1}')
    config = {
        "version": "1.5.2",
        "MAIN": {"MACHINE_DIR": (user_dir / "Machine").as_posix(), "MATLIB_DIR": ""},
        "GUI": {"UNIT_M": 0, "CSS_PATH": (user_dir / "GUI" / "x.css").as_posix()},
        "PLOT": {"FONT_SIZE_TITLE": 20},
    }
    (user_dir / "main_config_dict.json").write_text(json.dumps(config))
    return user_dir


def test_import_writes_nothing(tmp_path):
    env = dict(os.environ, APPDATA=str(tmp_path), HOME=str(tmp_path))
    del env["PYLEECAN_USER_DIR"]
    code = "import pyleecan.definitions, pyleecan.machine, pyleecan.plot.style"
    subprocess.run([sys.executable, "-c", code], env=env, check=True)
    names = {path.name for path in tmp_path.rglob("*")}
    assert not {"config.json", "Pyleecan.log", "machines", "Machine"} & names


def test_import_without_matplotlib():
    """The folders and the configuration do not need it"""
    code = "import sys, pyleecan.definitions; assert 'matplotlib' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True)


def test_colormap_of_the_user(user_dir):
    import numpy as np
    from matplotlib import colormaps

    (user_dir / "plot").mkdir(parents=True)
    np.save(user_dir / "plot" / "my_map.npy", np.linspace(0, 1, 12).reshape(3, 4))
    path = user_dir / "plot" / "pyleecan_color.json"
    for name, expected in (("my_map", "my_map"), ("jet", "jet"), ("none", "RdBu_r")):
        path.write_text(json.dumps({"COLOR_MAP": name}))
        assert get_config_dict()["PLOT"]["COLOR_DICT"]["COLOR_MAP"] == expected
    assert colormaps["my_map"].N == 3
    colormaps.unregister("my_map")


def test_fresh_start(user_dir):
    config = get_config_dict()
    assert not user_dir.exists()
    assert config["MAIN"]["MATLIB_DIR"] == (user_dir / "materials").as_posix()
    assert config["PLOT"]["COLOR_DICT"]["COLOR_MAP"]
    assert Path(config["GUI"]["CSS_PATH"]).is_file()
    init_user_dir()
    assert sorted(path.name for path in user_dir.iterdir()) == ["machines", "materials"]
    assert content(user_dir) == {}  # The library is not copied


def test_upgrade_from_v1(v1_dir):
    before = content(v1_dir)
    config = get_config_dict()
    # Configuration: the choices of the user, not the paths of v1
    assert config["GUI"]["UNIT_M"] == 0
    assert config["PLOT"]["FONT_SIZE_TITLE"] == 20
    assert config["MAIN"]["MACHINE_DIR"] == (v1_dir / "machines").as_posix()
    assert Path(config["GUI"]["CSS_PATH"]).is_file()
    init_user_dir()
    save_config_dict(config)
    after = content(v1_dir)
    # v1 files untouched: v1 does not see another version (it would erase the folders)
    assert {name: after[name] for name in before} == before
    assert {name for name in after if name.startswith("machines/")} == {
        "machines/my_machine.json",
        "machines/project/other.json",
    }
    assert {name for name in after if name.startswith("materials/")} == {
        "materials/Copper1.json"
    }


def test_new_version_keeps_the_files(v1_dir, monkeypatch):
    """The release blocker: v1 erased the folders when its version changed."""
    init_user_dir()
    (v1_dir / "machines" / "v2_machine.json").write_text("{}")
    before = content(v1_dir)
    monkeypatch.setattr("pyleecan.__version__", "99.0")
    get_config_dict()
    init_user_dir()
    assert content(v1_dir) == before


def test_old_v1_library_recognized(tmp_path):
    """Line endings do not count."""
    v1, v2 = tmp_path / "v1", tmp_path / "v2"
    v1.mkdir()
    data = (LIBRARY / "material" / "Copper1.json").read_bytes().replace(b"\r\n", b"\n")
    (v1 / "Copper1.json").write_bytes(data.replace(b"\n", b"\r\n"))
    (v1 / "mine.json").write_bytes(data)
    assert copy_user_files(str(v1), str(v2)) == 1
    assert content(v2) == {"mine.json": data}


def test_custom_folder_kept(user_dir, tmp_path):
    folder = tmp_path / "my_materials"
    folder.mkdir()
    config = get_config_dict()
    config["MAIN"]["MATLIB_DIR"] = folder.as_posix()
    save_config_dict(config)
    assert get_config_dict()["MAIN"]["MATLIB_DIR"] == folder.as_posix()
    folder.rename(tmp_path / "away")  # Not available: the default one is used
    config = get_config_dict()
    assert config["MAIN"]["MATLIB_DIR"] == (user_dir / "materials").as_posix()
    save_config_dict(config)
    (tmp_path / "away").rename(folder)
    assert get_config_dict()["MAIN"]["MATLIB_DIR"] == folder.as_posix()


def test_config_holds_the_changed_values_only(user_dir):
    config = get_config_dict()
    save_config_dict(config)
    assert json.loads((user_dir / "config.json").read_text()) == {}
    config["GUI"]["UNIT_M"] = 0
    save_config_dict(config)
    assert json.loads((user_dir / "config.json").read_text()) == {"GUI": {"UNIT_M": 0}}


def test_css(user_dir):
    """Style of the package, or of the user; path of a file which is not there any more"""
    library = Path(definitions.RES_PATH, "pyleecan.css").as_posix()
    config = get_config_dict()
    assert config["GUI"]["CSS_PATH"] == library and Path(library).is_file()
    # Saved when the file was in data/gui
    old = Path(definitions.MAIN_DIR, "data", "gui", "pyleecan.css").as_posix()
    user_dir.mkdir()
    saved = {"GUI": {"CSS_PATH": old, "UNIT_M": 0}}
    (user_dir / "config.json").write_text(json.dumps(saved))
    config = get_config_dict()
    assert config["GUI"]["CSS_PATH"] == library and config["GUI"]["UNIT_M"] == 0
    save_config_dict(config)
    assert json.loads((user_dir / "config.json").read_text()) == {"GUI": {"UNIT_M": 0}}
    # File of the user, in the folder of v1 or v2, or anywhere
    (user_dir / "gui").mkdir()
    (user_dir / "gui" / "pyleecan.css").write_text("QWidget {}")
    path = Path(get_config_dict()["GUI"]["CSS_PATH"])
    assert path.samefile(user_dir / "gui" / "pyleecan.css")
    config["GUI"]["CSS_PATH"] = (user_dir / "mine.css").as_posix()
    (user_dir / "mine.css").write_text("QWidget {}")
    save_config_dict(config)
    assert get_config_dict()["GUI"]["CSS_PATH"] == (user_dir / "mine.css").as_posix()


def test_unreadable_config(user_dir):
    user_dir.mkdir()
    (user_dir / "config.json").write_text('{"GUI": ')
    assert get_config_dict()["GUI"]["UNIT_M"] == 1


def test_colors_of_the_user(user_dir):
    (user_dir / "Plot").mkdir(parents=True)
    path = user_dir / "Plot" / "pyleecan_color.json"
    path.write_text('{"MAGNET_COLOR": "pink"}')
    colors = get_config_dict()["PLOT"]["COLOR_DICT"]
    assert colors["MAGNET_COLOR"] == "pink" and "COLOR_MAP" in colors


def test_matlib_of_the_user_and_library(user_dir):
    init_user_dir()
    Material(name="Copper1").save((user_dir / "materials" / "Copper1.json").as_posix())
    Material(name="Mine").save((user_dir / "materials" / "Mine.json").as_posix())
    folder = (user_dir / "materials").as_posix()
    names = [mat.name for mat in load_matlib(folder)[LIB_KEY]]
    assert names == ["Copper1", "Mine"]
    materials = {mat.name: mat for mat in load_matlib(folder, is_library=True)[LIB_KEY]}
    assert not is_library_file(materials["Copper1"].path)  # The one of the user
    assert "Mine" in materials
    assert is_library_file(materials["M400-50A"].path)
    assert list(materials) == sorted(materials)


def test_is_library_file(tmp_path):
    assert is_library_file(LIBRARY / "machine" / "x.json")
    assert not is_library_file(LIBRARY.as_posix() + "_other/x.json")
    assert not is_library_file(tmp_path)
    assert not is_library_file("")
