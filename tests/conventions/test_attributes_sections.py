"""Attributes sections of the class docstrings: written from the fields (tools/docs/write_attributes.py)."""

import sys

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "docs"))

from write_attributes import outdated_docstrings  # noqa: E402


def test_attributes_sections_up_to_date():
    """Every section matches the fields; else: uv run python tools/docs/write_attributes.py"""
    outdated = sorted(
        name for items in outdated_docstrings().values() for name, *_ in items
    )
    assert not outdated, (
        f"Attributes sections to write again ({', '.join(outdated)}): "
        "uv run python tools/docs/write_attributes.py"
    )
