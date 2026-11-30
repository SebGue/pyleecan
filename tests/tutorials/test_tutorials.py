"""Tutorials: imports of every notebook, execution on demand."""

import ast
import json
from importlib import import_module
from pathlib import Path

import pytest

TUTORIALS = Path(__file__).resolve().parents[2] / "tutorials"
NOTEBOOKS = sorted(
    path for path in TUTORIALS.rglob("*.ipynb") if "archive" not in path.parts
)


def name(path):
    return path.relative_to(TUTORIALS).as_posix()


def code_cells(path):
    notebook = json.loads(path.read_text(encoding="utf-8"))
    for number, cell in enumerate(notebook["cells"]):
        if cell["cell_type"] == "code":
            lines = "".join(cell["source"]).split("\n")
            yield (
                number,
                "\n".join(
                    "" if line.lstrip().startswith(("%", "!")) else line
                    for line in lines
                ),
            )


TO_UPDATE = {
    "webinar/webinar_pyleecan_basics.ipynb",
    "webinar/webinar_pyleecan_advanced_3_mesh_solution.ipynb",
}
"""Use classes removed in v1 already (_FEMMHandler, WindingCW2LT...)"""


@pytest.mark.parametrize("path", NOTEBOOKS, ids=name)
def test_imports(path):
    """Every name imported from pyleecan exists."""
    if name(path) in TO_UPDATE:
        pytest.xfail("to update (Phase 2 Step 9)")
    missing = []
    for number, code in code_cells(path):
        try:
            tree = ast.parse(code)
        except SyntaxError:  # Not a Python cell
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules = [(alias.name, None) for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                modules = [(node.module, alias.name) for alias in node.names]
            else:
                continue
            for module, item in modules:
                if module.split(".")[0] not in ("pyleecan", "SciDataTool"):
                    continue
                try:
                    found = import_module(module)
                    if item not in (None, "*") and not hasattr(found, item):
                        import_module(f"{module}.{item}")
                except ImportError as error:
                    missing.append(f"cell {number}: {module} {item} ({error})")
    assert missing == []


@pytest.mark.very_slow
@pytest.mark.femm
@pytest.mark.parametrize("path", sorted(TUTORIALS.glob("[0-9]*.ipynb")), ids=name)
def test_run(path):
    """Run the numbered tutorials (extra group "notebook")."""
    nbformat = pytest.importorskip("nbformat")
    preprocessors = pytest.importorskip("nbconvert.preprocessors")
    notebook = nbformat.reads(path.read_text(encoding="utf-8"), as_version=4)
    executor = preprocessors.ExecutePreprocessor(timeout=-1, kernel_name="python3")
    executor.preprocess(notebook, {"metadata": {"path": str(path.parent)}})
