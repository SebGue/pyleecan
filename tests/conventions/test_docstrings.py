"""Docstrings: one for each class, function and method, which matches the signature.

A one-line docstring is enough when it says everything. A section, when there is one, is
complete: every parameter, and no other one. A module without classes has a docstring
(``__init__.py`` apart; a class module is described by its class), and the summary of a class
describes it, not only its name. The fields are described in the Attributes section of their
class, not below them. A summary starts with a capital letter
(PEP 257; an identifier kept as written) and ends with a period (ruff D400 and D403 check the
functions and the periods, this test the capitals of the modules and classes).
"""

import ast
import re
from itertools import pairwise
from pathlib import Path

import pytest

from pyleecan._core.docstring_sections import attribute_descriptions
from pyleecan.definitions import MAIN_DIR
from tests.conventions.modules import package_modules

NO_CHECK = {
    "interfaces/femm/femm_handler.py",  # Wrappers of pyfemm: manual of FEMM
}
SECTION = re.compile(
    r"^\s*(Parameters|Other Parameters|Returns?|Yields|Raises|Attributes|Notes?"
    r"|Examples?|References|See Also|Warnings?)\s*:?\s*$"
)
CONTAINERS = (ast.Module, ast.ClassDef)


def modules():
    for path in [*Path(MAIN_DIR).glob("*.py"), *package_modules()]:
        name = path.relative_to(MAIN_DIR).as_posix()
        if name not in NO_CHECK and not path.name.startswith("ui_"):
            if "resources" not in path.parts:
                yield name, path


def sections(doc):
    """{name: lines} of the sections of a docstring."""
    found, name = {"": []}, ""
    for line in doc.split("\n"):
        match = SECTION.match(line)
        if match:
            name = match[1]
            found[name] = []
        elif not re.fullmatch(r"\s*[-=]+\s*", line):
            found[name].append(line)
    return found


def unknown_sections(doc):
    """Underlined titles which are not sections."""
    lines = doc.split("\n")
    for title, line in pairwise(lines):
        if re.fullmatch(r"\s*-{3,}\s*", line) and not SECTION.match(title):
            yield title.strip()


def entries(lines):
    """[(names, text of the line, has a description)] of a section of parameters."""
    lines = [line for line in lines if line.strip()]
    if not lines:
        return []
    size = min(len(line) - len(line.lstrip()) for line in lines)
    found = []
    for line in lines:
        if len(line) - len(line.lstrip()) == size:
            names = [x.strip().strip("*`") for x in line.split(":")[0].split(",")]
            found.append([names, line, False])
        else:
            found[-1][2] = True
    return found


def functions(tree):
    """(qualified name, function, class) of the functions which are not local."""
    for node in ast.walk(tree):
        if isinstance(node, CONTAINERS):
            owner = node.name if isinstance(node, ast.ClassDef) else None
            for item in node.body:
                if isinstance(item, ast.FunctionDef):
                    yield f"{owner}.{item.name}" if owner else item.name, item, owner


def is_stub(function):
    """``def name(...): ...`` (type checker)."""
    return all(
        isinstance(item, ast.Expr) and isinstance(item.value, ast.Constant)
        for item in function.body
    )


def problems(qualified, function, owner):
    """Problems of the docstring of a function."""
    if any(ast.unparse(x).endswith(".setter") for x in function.decorator_list):
        return
    doc = (ast.get_docstring(function) or "").strip()
    if not doc:
        if not function.name.startswith("_") and not is_stub(function):
            yield "no docstring"
        return
    for title in unknown_sections(doc):
        yield f"unknown section {title!r}"
    parts = sections(doc)
    if not "".join(parts[""]).strip():
        yield "no summary"
    if "Returns" in parts and not "".join(parts["Returns"]).strip():
        yield "empty section Returns"
    if "Parameters" not in parts or function.name.startswith("_"):
        return
    arguments = function.args
    names = [x.arg for x in (*arguments.posonlyargs, *arguments.args)]
    names += [x.arg for x in arguments.kwonlyargs]
    names += [x.arg for x in (arguments.vararg, arguments.kwarg) if x is not None]
    # The instance or class of a method is not listed (numpydoc)
    bound = names[0] if owner and names and names[0] in ("self", "cls") else None
    documented = []
    for items, line, has_text in entries(parts["Parameters"]):
        documented += items
        if bound in items:
            yield f"{bound} is documented"
            continue
        if not line.partition(":")[2].strip():
            yield f"{items[0]}: no type"
        if not has_text:
            yield f"{items[0]}: no description"
    for name in names:
        if name not in (*documented, bound):
            yield f"{name} is not documented"
    for name in documented:
        if name not in names:
            yield f"{name} is not a parameter"
        elif documented.count(name) > 1:
            yield f"{name} is documented twice"


IDENTIFIER = re.compile(r"[_\d`.()\[\]=]")
"""Characters of a first word which is an identifier or code (``var_simu``, ``obj.save``): kept as written"""


def starts_lowercase(text):
    """True when a docstring starts with a lowercase word which is not an identifier (PEP 257: a capital)."""
    words = (text or "").split()
    return bool(words) and words[0][:1].islower() and not IDENTIFIER.search(words[0])


def class_summary(node):
    """First paragraph of the docstring of a class, before any section."""
    head = "\n".join(sections(ast.get_docstring(node) or "")[""]).strip()
    return head.split("\n\n")[0]


@pytest.mark.parametrize(
    "name, path", [pytest.param(*item, id=item[0]) for item in modules()]
)
def test_docstrings(name, path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found = []
    classes = [node for node in ast.walk(tree) if isinstance(node, ast.ClassDef)]
    if not (classes or ast.get_docstring(tree)) and path.name != "__init__.py":
        found.append("module: no docstring")
    if starts_lowercase(ast.get_docstring(tree)):
        found.append("module: summary without a capital letter")
    for node in classes:
        summary = class_summary(node)
        if not summary:
            found.append(f"{node.name}: no summary")
        elif summary.rstrip(".").replace(" ", "") == node.name:
            found.append(f"{node.name}: the summary is the name of the class")
        elif starts_lowercase(summary):
            found.append(f"{node.name}: summary without a capital letter")
        if "\n" in summary:  # PEP 257: the details in a paragraph after it
            found.append(f"{node.name}: summary over several lines")
    for qualified, function, owner in functions(tree):
        for problem in problems(qualified, function, owner):
            found.append(f"{qualified} (line {function.lineno}): {problem}")
    for name, line in undocumented_attributes(tree.body):
        found.append(f"{name} (line {line}): attribute without docstring")
    assert found == []


NOT_ATTRIBUTES = {
    "__all__",
    "__version__",
    "__slots__",
    "__hash__",
    "model_config",
    "__test__",
}
"""Names of Python and pydantic, documented by them"""
NOT_CONSTANTS = {"TypeVar", "ContextVar"}
"""Calls whose result is not an attribute to document"""


def undocumented_attributes(body, owner="", in_section=frozenset()):
    """(name, line) of the attributes of a module or class without a docstring below them.

    The fields of a class are described in the Attributes section of its docstring
    (``in_section``), not below them. The ``if TYPE_CHECKING:`` blocks are skipped: they declare for the type
    checkers the fields of the daughter classes, which describe them.
    """
    for i, node in enumerate(body):
        if isinstance(node, ast.Assign):
            names = [t.id for t in node.targets if isinstance(t, ast.Name)]
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names = [node.target.id]
        else:
            names = []
        call = getattr(node, "value", None)
        is_constant = not (
            isinstance(call, ast.Call) and getattr(call.func, "id", "") in NOT_CONSTANTS
        )
        following = body[i + 1] if i + 1 < len(body) else None
        is_documented = (
            isinstance(following, ast.Expr)
            and isinstance(following.value, ast.Constant)
            and isinstance(following.value.value, str)
        )
        for name in names:
            if (
                name not in NOT_ATTRIBUTES
                and name not in in_section
                and is_constant
                and not is_documented
            ):
                yield owner + name, node.lineno
        if isinstance(node, ast.ClassDef):
            section = frozenset(attribute_descriptions(ast.get_docstring(node)))
            yield from undocumented_attributes(node.body, node.name + ".", section)
        elif (
            isinstance(node, ast.If) and getattr(node.test, "id", "") == "TYPE_CHECKING"
        ):
            continue
        elif isinstance(node, (ast.If, ast.Try)):
            yield from undocumented_attributes(node.body, owner, in_section)


def test_undocumented_attributes():
    """Attributes of modules and classes; not TypeVar, ContextVar, __all__."""
    code = '''
SIZE = 1
"""Size"""
LIMIT = 2
T = TypeVar("T")
value = 3
if True:
    _HIDDEN = 4

class A:
    """A.

    Attributes
    ----------
    width : float
        Width
    """

    COLOR: ClassVar = "r"
    NAME: ClassVar = "a"
    """Name"""
    width: float = 1.0
    height: float = 1.0

    if TYPE_CHECKING:
        depth: float = Field(init=False)
'''
    found = list(undocumented_attributes(ast.parse(code).body))
    assert found == [
        ("LIMIT", 4),
        ("value", 6),
        ("_HIDDEN", 8),
        ("A.COLOR", 19),
        ("A.height", 23),
    ]


def test_problems():
    """The check finds what is wrong."""
    code = '''
class A:
    def method(self, a, b, *, c=1):
        """Summary

        Parameters
        ----------
        self : B
            A B object
        a, x : int
            Values
        b
        b : int

        Returns
        -------
        """
        return a

    def other(self):
        return 1

    def stub(self): ...

    def unknown(self):
        """Summary

        Paramaters
        ----------
        """
'''
    tree = ast.parse(code)
    found = {
        name: list(problems(name, function, owner))
        for name, function, owner in functions(tree)
    }
    assert found["A.other"] == ["no docstring"]
    assert found["A.stub"] == []
    assert found["A.unknown"] == ["unknown section 'Paramaters'"]
    assert found["A.method"] == [
        "empty section Returns",
        "self is documented",
        "b: no type",
        "b: no description",
        "b: no description",
        "c is not documented",
        "x is not a parameter",
        "b is documented twice",
        "b is documented twice",
    ]


def escaped_docstrings(source):
    """Lines of the docstrings written with a line break escape (a real break in the text)."""
    lines = source.split("\n")
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
            if isinstance(node.value.value, str):
                text = "\n".join(lines[node.lineno - 1 : node.end_lineno])
                if "\\n" in text and text.lstrip()[:1] not in ("r", "R"):
                    yield node.lineno


@pytest.mark.parametrize("name, path", list(modules()))
def test_no_escape(name, path):
    """A docstring is read as text (editors, documentation): no line break escape."""
    assert list(escaped_docstrings(path.read_text(encoding="utf-8"))) == []


def test_escaped_docstrings():
    """A docstring with an escape is found, a raw one is not."""
    code = 'def f():\n    """One\\nTwo"""\n\n\ndef g():\n    r"""A \\n"""\n'
    assert list(escaped_docstrings(code)) == [2]
