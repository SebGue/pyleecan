"""Choice of the version of FEMM."""

import pytest

from pyleecan._core.errors import FEMMError
from pyleecan.definitions import config_dict
from pyleecan.interfaces.femm import handlers
from pyleecan.interfaces.femm.femm5_handler import _FEMM5Handler
from pyleecan.interfaces.femm.femm_pyleecan import femm_pyleecan


@pytest.mark.parametrize(
    "environment, config, has_42, path_5, platform, expected",
    [
        ("", "", True, "femm", "win32", "5.0"),
        ("", "", False, "femm", "linux", "5.0"),
        ("", "", True, None, "win32", "4.2"),
        ("", "", False, None, "win32", "5.0"),  # Error: 5.0 to install
        ("", "", False, None, "linux", "5.0"),  # Error: 5.0 to install
        ("", "5.0", True, None, "win32", "5.0"),
        ("4.2", "5.0", False, "femm", "win32", "4.2"),
    ],
)
def test_version(monkeypatch, environment, config, has_42, path_5, platform, expected):
    monkeypatch.setenv("PYLEECAN_FEMM", environment)
    monkeypatch.setitem(config_dict["MAIN"], "FEMM_VERSION", config)
    monkeypatch.setattr(handlers, "has_femm42", lambda: has_42)
    monkeypatch.setattr(handlers, "find_femm5", lambda: path_5)
    monkeypatch.setattr(handlers.sys, "platform", platform)
    assert handlers.femm_version() == expected
    if expected == "5.0":
        assert type(femm_pyleecan().handler) is _FEMM5Handler


def test_unknown_version(monkeypatch):
    monkeypatch.setenv("PYLEECAN_FEMM", "6.0")
    with pytest.raises(FEMMError, match=r"FEMM 6.0: the versions are 4.2, 5.0"):
        handlers.new_handler()
