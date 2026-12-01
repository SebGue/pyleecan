"""Choice of the handler: FEMM 4.2 (COM, wine on Linux) or FEMM 5.0 (TCP)."""

import os
import sys

from pyleecan._core.errors import FEMMError
from pyleecan.definitions import config_dict
from pyleecan.interfaces.femm.femm5_handler import _FEMM5Handler, find_femm5
from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

HANDLERS: dict[str, type[_FEMMHandler]] = {"4.2": _FEMMHandler, "5.0": _FEMM5Handler}
"""{version of FEMM: class of the handler}"""


def has_femm42() -> bool:
    """FEMM 4.2 is installed (Windows)."""
    if sys.platform != "win32":
        return False
    # Local import: Windows only
    import winreg

    try:
        winreg.CloseKey(winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, "femm.ActiveFEMM"))
    except OSError:
        return False
    return True


def femm_version() -> str:
    """Version of FEMM to use: "4.2" or "5.0".

    The environment variable PYLEECAN_FEMM, else config_dict["MAIN"]["FEMM_VERSION"], else the
    installed one (5.0 when both are).
    """
    version = os.environ.get("PYLEECAN_FEMM") or config_dict["MAIN"]["FEMM_VERSION"]
    if version:
        if version not in HANDLERS:
            raise FEMMError(f"FEMM {version}: the versions are {', '.join(HANDLERS)}")
        return version
    if find_femm5():
        return "5.0"
    # FEMM 4.2 can be run with wine on Linux: not looked for here
    is_none = sys.platform == "win32" and not has_femm42()
    return "5.0" if is_none else "4.2"


def new_handler() -> _FEMMHandler:
    """New handler of the version of FEMM to use, not connected to FEMM."""
    return HANDLERS[femm_version()]()
