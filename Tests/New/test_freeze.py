"""The generators leave the hand-written code unchanged."""

from pathlib import Path

import pytest

from pyleecan.definitions import MAIN_DIR


def test_all_methods_new_packages_frozen():
    from pyleecan.Generator.ClassGenerator.New.generate_methods_new import (
        FROZEN_PACKAGES,
    )

    subpackages = {
        path.name
        for path in Path(MAIN_DIR, "Methods_new").iterdir()
        if path.is_dir() and not path.name.startswith("_")
    }
    assert subpackages == set(FROZEN_PACKAGES)


def test_functions_are_frozen(monkeypatch):
    """Phase 2, increment B: the generators do not write the functions"""
    from pyleecan.Generator.ClassGenerator.New import generate_function_new_classes

    def fail(*args, **kwargs):
        raise AssertionError("the functions are frozen")

    monkeypatch.setattr(Path, "write_text", fail)
    assert generate_function_new_classes.generate_functions() == []


def test_gui_generator_writes_only_gen_modules(tmp_path, monkeypatch):
    """Phase 2, increment C: GUI_pydantic is hand-written"""
    from pyleecan.Generator.ClassGenerator.New import generate_gui_new

    (tmp_path / "GUI" / "Page").mkdir(parents=True)
    (tmp_path / "GUI" / "Page" / "Page.py").write_text("# legacy")
    with pytest.raises(FileNotFoundError):
        generate_gui_new.generate_gui(root=tmp_path)
    page = tmp_path / "GUI_pydantic" / "Page" / "Page.py"
    page.parent.mkdir(parents=True)
    page.write_text("# Hand-written")
    calls = []
    monkeypatch.setattr(
        generate_gui_new,
        "write_gen_classes",
        lambda legacy, target: calls.append((legacy, target)) or [],
    )
    assert generate_gui_new.generate_gui(root=tmp_path) == []
    assert page.read_text() == "# Hand-written"
    assert calls == [(tmp_path / "GUI", tmp_path / "GUI_pydantic")]
