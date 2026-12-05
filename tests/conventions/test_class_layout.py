"""Layout of the class modules (slot_w11.py: SlotW11): the class first, its body then its methods (the special
ones, the public ones, then the private ones, each group in alphabetical order), then the internal functions and
classes of the module (before the class only when its definition uses them).
"""

import ast

import pytest

from pyleecan.definitions import MAIN_DIR
from tests.conventions.modules import package_modules


def flat(name):
    """Name without _ in lowercase (slot_w11 and SlotW11: slotw11)."""
    return name.replace("_", "").lower()


def is_function(node):
    """Function or method definition."""
    return isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))


def used_when_run(nodes):
    """Names read when the statements run (not the bodies of their functions)."""
    found = set()

    def visit(node, is_top=False):
        if (is_function(node) or isinstance(node, ast.Lambda)) and not is_top:
            if is_function(node):
                for child in [*node.decorator_list, *node.args.defaults]:
                    visit(child)
            return
        if isinstance(node, ast.Name):
            found.add(node.id)
        for child in ast.iter_child_nodes(node):
            visit(child)

    for node in nodes:
        visit(node, is_top=isinstance(node, ast.ClassDef))
    return found


def needed_helpers(tree, index):
    """Functions and classes before the class used before its end (directly or by another)."""
    helpers = {
        n.name: n
        for n in tree.body[:index]
        if is_function(n) or isinstance(n, ast.ClassDef)
    }
    staying = [
        n for n in tree.body[: index + 1] if getattr(n, "name", None) not in helpers
    ]
    staying.append(tree.body[index])
    kept = set()
    while True:
        used = (
            used_when_run(staying + [helpers[name] for name in kept]) & helpers.keys()
        )
        if used <= kept:
            return kept
        kept |= used


def method_order(name):
    """Sort key of a method: special (``__eq__``), public, then private (``_helper``), alphabetical in each group."""
    if name.startswith("__") and name.endswith("__"):
        group = 0
    elif name.startswith("_"):
        group = 2
    else:
        group = 1
    return group, name.lower()


def problems(tree, stem):
    """Departures from the layout of a class module (none if it is not one)."""
    main = next(
        (
            n
            for n in tree.body
            if isinstance(n, ast.ClassDef) and flat(n.name) == flat(stem)
        ),
        None,
    )
    if main is None:
        return []
    found = []
    index = tree.body.index(main)
    needed = needed_helpers(tree, index)
    for node in tree.body[:index]:
        is_helper = is_function(node) or isinstance(node, ast.ClassDef)
        if is_helper and node.name not in needed:
            found.append(f"{node.name}: after {main.name} (not used before)")
    methods = [m for m in main.body if is_function(m)]
    names = [m.name for m in methods]
    if names != sorted(names, key=method_order):
        found.append(
            f"{main.name}: methods not in order (special, public, private; alphabetical in each)"
        )
    if methods:
        first = main.body.index(methods[0])
        for node in main.body[first:]:
            if not is_function(node):
                found.append(f"{main.name}, line {node.lineno}: body after the methods")
    return found


@pytest.mark.parametrize(
    "path",
    [
        pytest.param(path, id=path.relative_to(MAIN_DIR).as_posix())
        for path in package_modules()
        if not path.name.startswith("ui_")
    ],
)
def test_layout(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    assert problems(tree, path.stem) == []


def test_problems():
    code = """
def helper():
    pass

def needed(x):
    return x

class MyClass(Base):
    field: int = needed(1)

    def b(self):
        pass

    def A(self):
        pass

    other = 1
"""
    assert problems(ast.parse(code), "my_class") == [
        "helper: after MyClass (not used before)",
        "MyClass: methods not in order (special, public, private; alphabetical in each)",
        "MyClass, line 17: body after the methods",
    ]
    names = ["_private", "public_b", "__init__", "Public_a", "_Other", "__eq__"]
    assert sorted(names, key=method_order) == [
        "__eq__",
        "__init__",
        "Public_a",
        "public_b",
        "_Other",
        "_private",
    ]
    assert problems(ast.parse(code), "other_module") == []
