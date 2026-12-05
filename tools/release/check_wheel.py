"""Check of the wheel installed alone, without the extras (release workflow).

Run by the Python of a clean environment where only the wheel is installed:
``python tools/release/check_wheel.py 2.0.0``. The version, the public packages, a machine of the library and a
computation; the extras are not installed and their absence is named by the error.
"""

import sys
from importlib import import_module

PACKAGES = [
    "pyleecan.definitions",
    "pyleecan.electrical",
    "pyleecan.errors",
    "pyleecan.force",
    "pyleecan.geometry",
    "pyleecan.import_data",
    "pyleecan.loss",
    "pyleecan.machine",
    "pyleecan.magnetics",
    "pyleecan.material",
    "pyleecan.mechanics",
    "pyleecan.mesh",
    "pyleecan.model",
    "pyleecan.optimization",
    "pyleecan.output",
    "pyleecan.post",
    "pyleecan.scidatatool",
    "pyleecan.simulation",
    "pyleecan.slot",
    "pyleecan.use_case",
]
"""Public packages, each with every name of its ``__all__``"""


def main(argv: list[str]) -> int:
    """Check the installed wheel.

    Parameters
    ----------
    argv : list[str]
        Arguments: the version expected

    Returns
    -------
    status : int
        0 when every check passes (an error is raised otherwise)
    """
    import pyleecan

    (expected,) = argv
    assert pyleecan.__version__ == expected, (pyleecan.__version__, expected)
    for name in PACKAGES:
        module = import_module(name)
        for item in getattr(module, "__all__", ()):
            getattr(module, item)  # The lazy classes imported too
    from pyleecan import load_machine

    machine = load_machine("Toyota_Prius")
    assert abs(machine.comp_Rgap_mec() - 0.08) < 0.01
    # The extras are not installed: their error names them
    from pyleecan._core.lazy_modules import pv

    try:
        _ = pv.Plotter  # First access: the import
    except ImportError as error:
        assert "pip install pyleecan[mesh]" in str(error), error
    else:
        raise AssertionError("pyvista is installed: the environment is not clean")
    print(f"pyleecan {expected}: wheel checked without the extras")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
