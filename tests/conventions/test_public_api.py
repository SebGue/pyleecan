"""Public API: the one of the code is the one recorded (API policy, docs/developer/api_policy.md)."""

import difflib
import sys

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "api"))
sys.path.insert(0, str(REPO_DIR / "tools" / "release"))

from check_wheel import PACKAGES  # noqa: E402
from public_api import (  # noqa: E402
    PUBLIC_MODULES,
    RECORD,
    public_api,
    signature,
    type_name,
)


def test_public_api():
    """A change of the public API is recorded on purpose.

    If it fails: a name, field or method of the public API was added, renamed or removed, or its parameters changed.
    Record it (``python tools/api/public_api.py``) and say it in the CHANGELOG; after 2.0, a removal or a rename
    keeps the old name, deprecated, for at least one minor version (``pyleecan._core.deprecation``).
    """
    recorded = RECORD.read_text(encoding="utf-8").splitlines()
    current = public_api()
    diff = list(
        difflib.unified_diff(recorded, current, "recorded", "code", n=0, lineterm="")
    )
    assert not diff, (
        "Public API changed (record it: python tools/api/public_api.py):\n"
        + "\n".join(diff[:60])
    )


def test_wheel_packages():
    """The check of the wheel imports every public package."""
    assert set(PACKAGES) == set(PUBLIC_MODULES) - {"pyleecan"}


def test_lines():
    """Types without modules nor metadata, parameters without types, defaults written if simple."""
    from typing import Annotated, Literal

    def function(a, b: int = 1, *args, c=None, d=[1], **kwargs):  # noqa: B006
        pass

    def keywords(self, *, lam, x="text"):
        pass

    assert signature(function) == "(a, b=1, *args, c=None, d=..., **kwargs)"
    assert signature(keywords) == "(self, *, lam, x='text')"
    assert type_name(Annotated[float, "meta"] | None) == "float | None"
    assert type_name(list[Literal["B", "H"]]) == "list[Literal['B', 'H']]"
    assert type_name(dict[str, int]) == "dict[str, int]"
