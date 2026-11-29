"""Scripts of the switch to the v2 layout (tools/migration/switch_*.py)."""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "tools" / "migration"))

import switch_history  # noqa: E402
import switch_tree  # noqa: E402

REWRITER = switch_tree.Rewriter(switch_tree.module_map(switch_tree.rows()))


@pytest.mark.parametrize(
    "source, expected",
    [
        (
            "from pyleecan.Classes_pydantic.slot.slot_w11 import SlotW11\n",
            "from pyleecan.slot.slot_w11 import SlotW11\n",
        ),
        (
            "from pyleecan.classes_common.errors import CheckMinError\n",
            "from pyleecan._core.errors import CheckMinError\n",
        ),
        (
            "from Tests.New._test_paths import save_path\n",
            "from tests._test_paths import save_path\n",
        ),
        (
            "from pyleecan.GUI_pydantic.Tools.FloatEdit import FloatEdit\n",
            "from pyleecan.gui.tools.float_edit import FloatEdit\n",
        ),
        # Module imported from its package: its name is kept in the module
        (
            "from pyleecan.Classes_pydantic import _import\n",
            "from pyleecan._core import class_lookup as _import\n",
        ),
    ],
)
def test_imports(source, expected):
    assert REWRITER.rewrite(source) == expected


def test_data_paths():
    text = 'join(DATA_DIR, "Machine", "Toyota_Prius.json")'
    assert switch_tree.data_paths(text) == 'join(DATA_DIR, "machine", "Toyota_Prius.json")'


def test_white_space():
    content = b"def f(self):\r\n\r\n    return 1\r\n"
    assert switch_history.white_space(content, False) == b"def f(self):\n\n    return 1\n"
    assert (
        switch_history.white_space(content, True)
        == b"    def f(self):\n\n        return 1\n"
    )


def test_legacy_sources():
    """The methods of a class are put together in the order of its module"""
    row = {"final": "src/pyleecan/slot/a.py", "current": "", "action": "inline"}
    table = [
        {**row, "legacy": "src/pyleecan/Methods/Slot/A/second.py"},
        {**row, "legacy": "src/pyleecan/Methods/Slot/A/first.py"},
    ]
    final = {"src/pyleecan/slot/a.py": b"class A:\n    def first(): ...\n    def second(): ...\n"}
    sources = switch_history.legacy_sources(table, final)["src/pyleecan/slot/a.py"]
    assert [(Path(path).stem, indented) for path, indented in sources] == [
        ("first", True),
        ("second", True),
    ]
