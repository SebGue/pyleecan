"""Attributes sections of the class docstrings: the descriptions of the fields, the rest written from the fields (tools/docs/write_attributes.py)."""

import sys

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "docs"))

from write_attributes import outdated_docstrings  # noqa: E402


def own_fields():
    """(class name, class, field name) of the own fields of every Pyleecan class."""
    from pyleecan._core.class_info import ClassInfo, _own_annotations

    for name, info in ClassInfo().get_dict().items():
        cls = info["class"]
        for field in _own_annotations(cls):
            if field in cls.model_fields:
                yield name, cls, field


def test_attributes_sections_up_to_date():
    """Every section matches the fields; else: uv run python tools/docs/write_attributes.py."""
    outdated = sorted(
        name for items in outdated_docstrings().values() for name, *_ in items
    )
    assert not outdated, (
        f"Attributes sections to write again ({', '.join(outdated)}): "
        "uv run python tools/docs/write_attributes.py"
    )


def test_every_field_described():
    """Every field has a description in the Attributes section of its class (hover, GUI)."""
    missing = [
        f"{name}.{field}"
        for name, cls, field in own_fields()
        if not cls.model_fields[field].description
    ]
    assert not missing, f"Fields without description in the Attributes section: {missing}"


def test_no_docstring_below_the_fields():
    """A field described in the section has no docstring below it (the editors would show both)."""
    from pyleecan._core.docstring_sections import source_attribute_docstrings

    found = []
    for name, cls in {name: cls for name, cls, _ in own_fields()}.items():
        below = source_attribute_docstrings(cls)
        found += [f"{name}.{field}" for field in below if field in cls.model_fields]
    assert not found, f"Docstrings below fields, to keep in the Attributes section only: {found}"


def test_units_in_the_descriptions():
    """The unit of a field ends its description (``Slot isthmus width [m]``), not in json_schema_extra."""
    found = [
        f"{name}.{field}"
        for name, cls, field in own_fields()
        if "unit" in (cls.model_fields[field].json_schema_extra or {})
    ]
    assert not found, f"Units to write at the end of the description of the field: {found}"


def test_field_descriptions_style():
    """A field description starts with a capital letter and has no final period.

    A short phrase shown when hovering the field and in the GUI, ending with its unit
    (``Slot isthmus width [m]``).
    """
    from pyleecan._core.docstring_sections import description_text
    from tests.conventions.test_docstrings import starts_lowercase

    found = []
    for name, cls, field in own_fields():
        text = description_text(cls.model_fields[field].description)
        if starts_lowercase(text):
            found.append(f"{name}.{field}: no capital letter")
        if text.endswith(".") and not text.endswith(("..", "etc.", "e.g.", "i.e.")):
            found.append(f"{name}.{field}: final period")
    assert not found, found
