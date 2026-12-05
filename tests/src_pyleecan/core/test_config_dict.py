"""Saving of the user config file (save_config_dict).

The file is written only when its content changes, and atomically.
"""

import json
import threading
from os import listdir
from os.path import getmtime

import pytest

from pyleecan._core.config import paths
from pyleecan._core.config.config import save_config_dict


@pytest.fixture
def conf_path(tmp_path, monkeypatch):
    path = tmp_path / "config.json"
    monkeypatch.setattr(paths, "CONF_PATH", str(path))
    return path


def test_same_content_as_json_dump(conf_path, tmp_path):
    config = {"b": {"y": [1, 2]}, "a": "text"}
    save_config_dict(config)
    expected = tmp_path / "expected.json"
    with open(expected, "w", newline="\n", encoding="utf-8") as expected_file:
        json.dump(config, expected_file, sort_keys=True, indent=4, separators=(",", ": "))
    assert conf_path.read_bytes() == expected.read_bytes()
    assert sorted(listdir(tmp_path)) == ["config.json", "expected.json"]


def test_unchanged_config_is_not_written(conf_path):
    save_config_dict({"a": 1})
    mtime = getmtime(conf_path)
    save_config_dict({"a": 1})
    assert getmtime(conf_path) == mtime
    save_config_dict({"a": 2})
    assert json.loads(conf_path.read_text()) == {"a": 2}


def test_readers_never_see_a_partial_file(conf_path):
    configs = [{"key": "x" * 5000}, {"key": "y" * 10, "other": list(range(500))}]
    save_config_dict(configs[0])
    errors = []

    def write():
        for index in range(100):
            save_config_dict(configs[index % 2])

    writer = threading.Thread(target=write)
    writer.start()
    while writer.is_alive():
        try:
            with open(conf_path, encoding="utf-8") as config_file:
                assert json.load(config_file) in configs
        except PermissionError:
            pass  # Windows: the file is being replaced
        except json.JSONDecodeError as error:
            errors.append(error)
    writer.join()
    assert not errors


def test_colors_read_when_used(monkeypatch):
    """A change of the configuration is seen without a new start."""
    from pyleecan.definitions import config_dict
    from pyleecan.machine import Frame
    from pyleecan.slot import HoleM50, SlotW11

    monkeypatch.setitem(config_dict["PLOT"]["COLOR_DICT"], "ROTOR_COLOR", "r")
    monkeypatch.setitem(config_dict["PLOT"]["COLOR_DICT"], "FRAME_COLOR", "b")
    monkeypatch.setitem(config_dict["PLOT"]["COLOR_DICT"], "MAGNET_COLOR", "g")
    assert SlotW11.ROTOR_COLOR == "r"
    assert Frame().FRAME_COLOR == "b"
    assert HoleM50.MAGNET_COLOR == "g"
