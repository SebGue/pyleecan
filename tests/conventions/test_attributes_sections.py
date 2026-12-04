"""Attributes sections of the class docstrings: written from the fields and their docstrings (tools/docs/write_attributes.py)."""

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


def test_every_field_documented():
    """Every field has a docstring below it (the hover of the editors, the source of the section)"""
    from pyleecan._core.class_info import ClassInfo, _own_annotations
    from pyleecan._core.docstring_sections import source_attribute_docstrings

    missing = []
    for name, info in ClassInfo().get_dict().items():
        cls = info["class"]
        documented = source_attribute_docstrings(cls)
        missing += [
            f"{name}.{field}"
            for field in _own_annotations(cls)
            if field in cls.model_fields and not documented.get(field)
        ]
    assert not missing, f"Fields without a docstring below them: {missing}"
