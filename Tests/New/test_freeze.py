"""Step 12 freeze: the generators leave the hand-written code unchanged."""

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


def test_hand_written_function_modules_exist():
    from pyleecan.Generator.ClassGenerator.New.generate_function_new_classes import (
        HAND_WRITTEN_FUNCTION_MODULES,
    )

    for name in HAND_WRITTEN_FUNCTION_MODULES:
        assert Path(MAIN_DIR, "Functions_new", name).is_file(), name


def test_functions_generator_keeps_hand_written_modules(tmp_path):
    from pyleecan.Generator.ClassGenerator.New.generate_function_new_classes import (
        generate_functions,
    )

    source = tmp_path / "Functions"
    source.mkdir()
    (source / "helper.py").write_text("def helper():\n    return 1\n")
    (source / "kept.py").write_text("def kept():\n    return 'legacy'\n")
    classes = tmp_path / "Classes_new"
    classes.mkdir()
    output = tmp_path / "Functions_new"
    output.mkdir()
    (output / "kept.py").write_text("# Hand-written\n")
    with pytest.raises(FileNotFoundError):
        generate_functions(source, output, classes, hand_written={"missing.py"})
    generate_functions(source, output, classes, hand_written={"kept.py"})
    assert (output / "kept.py").read_text() == "# Hand-written\n"
    assert (output / "helper.py").is_file()


def test_functions_are_frozen(monkeypatch):
    """Phase 2, increment B: the generators do not write the functions"""
    from pyleecan.Generator.ClassGenerator.New import (
        generate_function_new_classes,
        generate_function_pydantic,
    )

    def fail(*args, **kwargs):
        raise AssertionError("the functions are frozen")

    monkeypatch.setattr(Path, "write_text", fail)
    monkeypatch.setattr(generate_function_pydantic.shutil, "rmtree", fail)
    assert generate_function_new_classes.generate_functions() == []
    assert generate_function_pydantic.generate_functions_pydantic() == 0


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


def test_frozen_tests_new_tree_is_left_unchanged(tmp_path):
    """Step 16: Tests/New is hand-maintained, the test generator copies nothing."""
    from pyleecan.Generator.ClassGenerator.New.generate_test_new_classes import (
        TEST_FOLDERS,
        TESTS_NEW_FROZEN,
        generate_tests,
    )

    assert TESTS_NEW_FROZEN
    tests_dir = tmp_path / "Tests"
    class_dir = tmp_path / "Classes_new"
    class_dir.mkdir()
    for folder in TEST_FOLDERS:
        (tests_dir / folder).mkdir(parents=True)
    (tests_dir / "Methods" / "test_sample.py").write_text("legacy = 1\n")
    kept = tests_dir / "New" / "Methods" / "test_sample.py"
    kept.parent.mkdir(parents=True)
    kept.write_text("# Hand-maintained\n")
    assert generate_tests(tests_dir, class_dir) == []
    assert kept.read_text() == "# Hand-maintained\n"
