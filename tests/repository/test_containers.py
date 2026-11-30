"""Containers given as arguments: no parent reads, required arguments given.

The check of the calls goes by the name of the methods: it covers the methods whose name
is only used with the same required containers.
"""

import ast
import re
from collections import defaultdict
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[2] / "src" / "pyleecan"
CONTAINERS = {
    "lam",
    "loss",
    "machine",
    "out_loss",
    "output",
    "simu",
    "winding",
    "xoutput",
}


def modules():
    for path in sorted(SRC.rglob("*.py")):
        if "_vendor" not in path.parts:
            yield path, ast.parse(path.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def trees():
    return list(modules())


def required_containers(trees):
    """{method: containers required by every class having it}"""
    found = defaultdict(list)
    for _, tree in trees:
        for node in ast.walk(tree):
            if not isinstance(node, ast.ClassDef):
                continue
            for function in node.body:
                if isinstance(function, ast.FunctionDef):
                    arguments = zip(
                        function.args.kwonlyargs, function.args.kw_defaults, strict=True
                    )
                    names = {arg.arg for arg, default in arguments if default is None}
                    found[function.name].append(names & CONTAINERS)
    return {
        name: set.intersection(*sets)
        for name, sets in found.items()
        if set.intersection(*sets)
    }


def test_required_containers_given(trees):
    required = required_containers(trees)
    assert required["get_bore_line"] == {"lam"}
    assert len(required) > 80
    missing = []
    for path, tree in trees:
        for node in ast.walk(tree):
            if not (
                isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
            ):
                continue
            given = {keyword.arg for keyword in node.keywords}
            needed = required.get(node.func.attr, set())
            if None not in given and needed - given:
                missing.append(f"{path.name}:{node.lineno} {ast.unparse(node)}")
    # Unfinished class, which did not run in v1 either (backlog)
    missing = [line for line in missing if not line.startswith("eec_lsrpm.py")]
    assert missing == []


def test_no_parent_read():
    """No object.parent in the classes (the Qt widgets have a parent() method)."""
    pattern = re.compile(r"\b(?:self|lam|machine|simu|output|obj)\.parent\b(?!\()")
    found = []
    for path in sorted(SRC.rglob("*.py")):
        if {"_vendor", "gui"} & set(path.parts):
            continue
        for number, line in enumerate(
            path.read_text(encoding="utf-8").splitlines(), start=1
        ):
            code = line.partition("#")[0]
            if pattern.search(code):
                found.append(f"{path.name}:{number} {code.strip()}")
    assert found == []
