"""Names of the machines of the library by class (tools/library/write_machine_names.py)."""

import sys
from typing import get_args

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "library"))

from write_machine_names import machine_classes, main  # noqa: E402

from pyleecan import load_machine  # noqa: E402
from pyleecan._core.io import machine_names  # noqa: E402


def test_machine_names_up_to_date():
    """The module matches the library; else: uv run python tools/library/write_machine_names.py."""
    assert main(["--check"]) == 0, (
        "Machines of the library changed: uv run python tools/library/write_machine_names.py"
    )


def test_machine_names_by_class():
    """A Literal of names by class of machine, the names of the library."""
    for cls, names in machine_classes().items():
        assert list(get_args(getattr(machine_names, f"{cls}Name"))) == names
    assert "Toyota_Prius" in machine_classes()["MachineIPMSM"]
    assert type(load_machine("Toyota_Prius")).__name__ == "MachineIPMSM"
