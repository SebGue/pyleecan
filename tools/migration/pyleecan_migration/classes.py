"""Convert user classes of pyleecan v1 (CSV file and methods) to v2 pydantic classes.

    pyleecan-migrate classes MySlot.csv --methods Methods/ --output my_package/

One module per class: the fields from the CSV file, the methods in the class. The code
of the methods is converted by ``convert.py``; besides:

- the containers read with ``self.parent`` become arguments (``lam``, ``machine``...),
  given to the other methods of the object that need them;
- ``super(type(self), self)`` becomes ``super()``.

A class of pyleecan modified by the user is compared to v1 (``v1_classes.json``): a
subclass with the changes only is written. Nothing is guessed: what is not sure is in
the report.
"""

import ast
import builtins
import csv
import hashlib
import io
import json
import keyword
import re
import tokenize
from dataclasses import dataclass, field
from pathlib import Path

from pyleecan_migration.convert import MigrationMap, Report, convert_source

V1_PATH = Path(__file__).with_name("v1_classes.json")

PARENTS = {
    # Family -> containers of its objects: self.parent, self.parent.parent...
    "Slot": ("lam", "machine"),
    "Hole": ("lam", "machine"),
    "Winding": ("lam", "machine"),
    "Conductor": ("winding", "lam", "machine"),
    "EndWinding": ("winding", "lam", "machine"),
    "Bore": ("lam", "machine"),
    "Notch": ("lam", "machine"),
    "Skew": ("lam", "machine"),
    "Lamination": ("machine",),
    "Frame": ("machine",),
    "OutElec": ("output",),
    "OutMag": ("output",),
    "OutLoss": ("output",),
    "OutForce": ("output",),
    "OutGeo": ("output",),
    "OutStruct": ("output",),
}

MODEL_MODULE = "pyleecan.model"
"""Public names for the user classes: PyleecanModel, NDArray, Complex"""

TYPES = {
    "float": "float",
    "int": "int",
    "str": "str",
    "bool": "bool",
    "complex": "Complex",
    "ndarray": "NDArray",
    "dict": "dict[str, Any]",
    "list": "list[Any]",
    "[]": "list[Any]",
    "{}": "dict[str, Any]",
    "function": "Callable[..., Any]",
    "": "Any",
}

IMPORTS = {
    "Any": "typing",
    "Callable": "typing",
    "ClassVar": "typing",
    "Field": "pydantic",
    "Complex": MODEL_MODULE,
    "NDArray": MODEL_MODULE,
    "PyleecanModel": MODEL_MODULE,
}


# ---------------------------------------------------------------------------
# CSV files


@dataclass
class LegacyClass:
    """Content of the CSV file of a class."""

    name: str
    package: str = ""
    mother: str = ""
    desc: str = ""
    properties: list = field(default_factory=list)
    methods: list = field(default_factory=list)
    constants: dict = field(default_factory=dict)


def read_class(path):
    """Read the CSV file of a class (both v1 layouts: one or two tables).

    Parameters
    ----------
    path : str or Path
        Path of the CSV file (its name is the name of the class)

    Returns
    -------
    legacy : LegacyClass
        Content of the file
    """
    path = Path(path)
    data = path.read_bytes()
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = data.decode("cp1252")
    head = text.partition("\n")[0]
    delimiter = ";" if head.count(";") > head.count(",") else ","
    rows = list(csv.reader(io.StringIO(text), delimiter=delimiter))
    if not rows or not rows[0] or rows[0][0].strip() != "Variable name":
        raise ValueError(f"{path}: not the CSV file of a pyleecan class")
    rows = [[cell.strip() for cell in row] + [""] * (15 - len(row)) for row in rows]
    header = next(
        (n for n, row in enumerate(rows) if row[:2] == ["Package", "Inherit"]), None
    )
    if header is None:  # Side by side
        first, second, shift = rows[1:], rows[1:], 9
    else:
        first, second, shift = rows[1:header], rows[header + 1 :], 0
    legacy = LegacyClass(path.stem)
    for row in first:
        if row[0]:
            legacy.properties.append(
                {
                    "name": row[0],
                    "unit": row[1],
                    "desc": row[2].replace("\\\\", "\\"),
                    "type": row[4],
                    "value": row[5],
                    "min": row[6].replace(",", "."),
                    "max": row[7].replace(",", "."),
                    "as_dict": row[8],
                }
            )
    table = [row[shift:] for row in second]
    if table:
        legacy.package, legacy.mother, _, _, _, legacy.desc = table[0][:6]
    for row in table:
        if row[2]:
            legacy.methods.append(row[2])
        if row[3]:
            legacy.constants[row[3]] = row[4]
    return legacy


def module_name(class_name, classes=None):
    """Module of a class: ``SlotMine2`` -> ``slot_mine2`` (rule of pyleecan v2).

    A name starting with the name of a v2 class keeps the module of that class:
    ``LUTdqGrid`` -> ``lut_dq_grid`` (``LUTdq`` is in ``lut_dq``), as the v2 names do not
    all follow the rule (``OPdq``, ``Data1D``).

    Parameters
    ----------
    class_name : str
        Name of the class
    classes : dict, optional
        {v2 class: {"module": "pyleecan.package.module", ...}} (classes of the migration map)

    Returns
    -------
    name : str
        Name of the module
    """
    for known in sorted(classes or {}, key=len, reverse=True):
        rest = class_name[len(known) :]
        if class_name.startswith(known) and (
            not rest or rest[0].isupper() or rest[0].isdigit()
        ):
            module = classes[known]["module"].rpartition(".")[2]
            return module + "_" + module_name(rest) if rest else module
    name = re.sub(r"([A-Z]+)([A-Z][a-z])", r"\1_\2", class_name)
    name = re.sub(r"([a-z])([A-Z])", r"\1_\2", name)
    name = re.sub(r"([0-9])([A-Z][a-z])", r"\1_\2", name).lower()
    return name + "_" if keyword.iskeyword(name) else name


def method_digest(source):
    """Source of a method without spaces and comments, to compare with v1."""
    lines = source.replace("\r\n", "\n").split("\n")
    text = "".join(line for line in lines if not line.lstrip().startswith("#"))
    return re.sub(r"\s+", "", text)


# ---------------------------------------------------------------------------
# Fields


class _Fields:
    """Source of the fields of a class."""

    def __init__(self, classes, report, module):
        self.classes = classes  # v1 name -> (module, v2 name)
        self.module = module
        self.report = report
        self.imports = set()  # (module, name)
        self.modules = set()  # Modules imported by name
        self.field_names = set()
        self.section = []  # Lines of the Attributes section of the class docstring

    def use(self, name):
        self.imports.add((self.module(IMPORTS[name]), name))
        return name

    def class_type(self, name, prop):
        if name in self.classes:
            module, new = self.classes[name]
            if new in self.field_names:  # OP: OP | None
                self.imports.add((module, f"{new} as _{new}Type"))
                return f"_{new}Type"
            self.imports.add((module, new))
            return new
        self.report.add(0, "type", f"{prop['name']}: unknown class {name}, Any used")
        return self.use("Any")

    def annotation(self, prop):
        """(annotation, kind) of a property; kind: value, list, dict, class."""
        kind = prop["type"]
        if kind in TYPES:
            text = TYPES[kind]
            for name in re.findall(r"\w+", text):
                if name in IMPORTS:
                    self.use(name)
            if text.startswith(("list", "dict")):
                return text, text[:4]
            return text, "value"
        if kind[0] == "[" and kind[-1] == "]":
            return f"list[{self.class_type(kind[1:-1], prop)}]", "list"
        if kind[0] == "{" and kind[-1] == "}":
            return f"dict[str, {self.class_type(kind[1:-1], prop)}]", "dict"
        if "." in kind:
            self.modules.add(kind.rpartition(".")[0])
            return kind, "value"
        return self.class_type(kind, prop), "class"

    def number(self, prop, key):
        """Source of a number of the file, None if it is not one."""
        text = prop[key].replace(",", ".") if prop["type"] == "float" else prop[key]
        try:
            value = ast.literal_eval(text)
        except (ValueError, SyntaxError):
            self.report.add(0, "value", f"{prop['name']}: {key} {text!r} not a number")
            return None
        if prop["type"] == "int" and isinstance(value, float) and value.is_integer():
            value = int(value)
        return repr(value)

    def default(self, prop, annotation, kind):
        """(annotation, keyword of Field, source) of the default value."""
        value, name = prop["value"], prop["type"]
        optional = f"{annotation} | None"
        if annotation == "Any":
            optional = annotation
        if value == "None":
            return optional, "default", "None"
        if kind in ("list", "dict"):
            if value in ("", "[]", "{}", "-1"):
                return annotation, "default_factory", kind
            try:
                value = ast.literal_eval(value)
            except (ValueError, SyntaxError):
                self.report.add(0, "value", f"{prop['name']}: default {value!r}")
                return optional, "default", "None"
            return annotation, "default_factory", f"lambda: {value!r}"
        if kind == "class":
            if value in ("", "-1") and annotation != "Any":
                return annotation, "default_factory", annotation
            if value not in ("", "-1"):
                self.report.add(0, "value", f"{prop['name']}: default {value!r}")
            return optional, "default", "None"
        if name == "str":
            return annotation, "default", json.dumps(value, ensure_ascii=False)
        if value == "" or name in ("ndarray", "function") or "." in name:
            if value not in ("", "-1"):
                self.report.add(0, "value", f"{prop['name']}: default {value!r}")
            return optional, "default", "None"
        if name == "bool":
            if value in ("0", "1", "True", "False"):
                return annotation, "default", str(value in ("1", "True"))
            self.report.add(0, "value", f"{prop['name']}: default {value!r}")
            return optional, "default", "None"
        number = self.number(prop, "value")
        if number is None:
            return optional, "default", "None"
        return annotation, "default", number

    def field(self, prop):
        """Lines of a field."""
        name = prop["name"]
        annotation, kind = self.annotation(prop)
        annotation, key, default = self.default(prop, annotation, kind)
        options = []
        if name.startswith("_"):
            options.append(f'alias="{name}"')
            name = name.lstrip("_")
        if prop["type"] in ("float", "int"):
            for bound, option in (("min", "ge"), ("max", "le")):
                if prop[bound]:
                    number = self.number(prop, bound)
                    if number is not None:
                        options.append(f"{option}={number}")
        extra = {}
        if prop["as_dict"] not in ("", "0"):
            extra["as_dict"] = prop["as_dict"]
        if extra:
            options.append(f"json_schema_extra={extra!r}")
        if key == "default" and not options:
            value = default
        else:
            value = f"{self.use('Field')}({', '.join([f'{key}={default}', *options])})"
        # Described in the Attributes section of the class docstring (hover of the editors, read
        # at run time, also without the source), as the classes of pyleecan
        details = [doc_type(annotation)]
        details.append(f"default {doc_default(key, default)}")
        for bound, word in (("ge", "minimum"), ("le", "maximum")):
            for option in options:
                if option.startswith(f"{bound}="):
                    details.append(f"{word} {option[len(bound) + 1 :]}")
        self.section.append(f"{name} : {', '.join(details)}")
        desc = " ".join(prop["desc"].split())
        if prop["unit"] not in ("", "-"):  # At the end of the description: W0 width [m]
            desc = f"{desc.removesuffix('.')} [{prop['unit']}]".strip()
        if desc:
            self.section.append("    " + desc)
        return [f"{name}: {annotation} = {value}"]


def docstring(text):
    text = text.replace("\\", "\\\\").replace('"""', "'''")
    return f'"""{text} """' if text.endswith('"') else f'"""{text}"""'


def class_docstring(desc, section):
    """Lines of the docstring of a class, with its Attributes section (``W0 : float, minimum 0``)."""
    if not section:
        return [docstring(desc)]
    lines = [desc, "", "Attributes", "----------", *section]
    lines = [line.replace("\\", "\\\\").replace('"""', "'''") for line in lines]
    return ['"""' + lines[0], *lines[1:], '"""']


def doc_type(annotation):
    """Type of a field as written by pyleecan in the Attributes sections (``attributes_section``)."""
    optional = annotation.endswith(" | None")
    text = annotation.removesuffix(" | None")
    names = {
        "NDArray": "ndarray",
        "Complex": "complex",
        "Callable[..., Any]": "function",
        "list[Any]": "list",
        "dict[str, Any]": "dict",
    }
    if text in names:
        text = names[text]
    elif text.startswith("list["):
        text = "[" + doc_type(text[5:-1]) + "]"
    elif text.startswith("dict[str, "):
        text = "{" + doc_type(text[10:-1]) + "}"
    elif text.startswith("_") and text.endswith("Type"):  # OP: _OPType | None
        text = text[1:-4]
    return text + " or None" if optional and text != "Any" else text


def doc_default(key, source):
    """Default of a field as written by pyleecan in the Attributes sections."""
    if key == "default":
        return source
    if source in ("list", "dict"):
        return "[]" if source == "list" else "{}"
    if source.startswith("lambda: "):
        return source[len("lambda: ") :]
    return source + "()"  # Class


# ---------------------------------------------------------------------------
# Methods


class _Edits:
    """Edits of the source of a module, located by its nodes."""

    def __init__(self, source):
        self.data = source.encode("utf-8")
        self.tree = ast.parse(source)
        self.offsets = [0]
        for index, value in enumerate(self.data):
            if value == 10:
                self.offsets.append(index + 1)
        self.edits = []

    def start(self, node):
        return self.offsets[node.lineno - 1] + node.col_offset

    def end(self, node):
        return self.offsets[node.end_lineno - 1] + node.end_col_offset

    def add(self, start, end, text):
        self.edits.append((start, end, text))

    def add_keywords(self, call, keywords):
        if not keywords:
            return
        arguments = [*call.args, *call.keywords]
        position = self.end(call) - 1
        text = ", ".join(keywords)
        if arguments:
            position, text = max(map(self.end, arguments)), ", " + text
        self.add(position, position, text)

    def apply(self):
        data = self.data
        for start, end, text in sorted(self.edits, key=lambda e: e[:2], reverse=True):
            data = data[:start] + text.encode("utf-8") + data[end:]
        return data.decode("utf-8")


def parent_depth(node):
    """1 for ``self.parent``, 2 for ``self.parent.parent``, 0 for the rest."""
    depth = 0
    while isinstance(node, ast.Attribute) and node.attr == "parent":
        depth, node = depth + 1, node.value
    return depth if isinstance(node, ast.Name) and node.id == "self" else 0


def own_call(node):
    """Name of the method called on the object itself, None for the rest."""
    if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)):
        return None
    owner = node.func.value
    if isinstance(owner, ast.Name) and owner.id == "self":
        return node.func.attr
    if isinstance(owner, ast.Call) and isinstance(owner.func, ast.Name):
        if owner.func.id == "super":
            return node.func.attr
    if node.args and isinstance(node.args[0], ast.Name) and node.args[0].id == "self":
        if isinstance(owner, ast.Name) and owner.id[:1].isupper():  # Slot.method(self)
            return node.func.attr
    return None


class _Method:
    """A method file of a user class."""

    def __init__(self, name, path, package_parts):
        self.name = name.rpartition(".")[2]
        self.path = path
        data = path.read_bytes()
        try:
            source = data.decode("utf-8-sig")
        except UnicodeDecodeError:
            source = data.decode("cp1252")
        self.source = absolute_imports(source.replace("\r\n", "\n"), package_parts)
        self.tree = ast.parse(self.source)
        self.needs = set()

    @property
    def function(self):
        for node in self.tree.body:
            if isinstance(node, ast.FunctionDef) and node.name == self.name:
                return node
        return None

    def parameters(self):
        arguments = self.function.args
        return {
            a.arg
            for a in (*arguments.posonlyargs, *arguments.args, *arguments.kwonlyargs)
        }

    def needed_containers(self, chain, needs):
        """Containers read by the method, or by the methods of the object it calls."""
        found = set(self.needs)
        inside = {  # self.parent of self.parent.parent
            id(node.value)
            for node in ast.walk(self.function)
            if isinstance(node, ast.Attribute) and parent_depth(node) > 1
        }
        for node in ast.walk(self.function):
            depth = parent_depth(node)
            if 0 < depth <= len(chain) and id(node) not in inside:
                found.add(chain[depth - 1])
            name = own_call(node)
            if name:
                found |= needs.get(name, set())
        return found

    def give_containers(self, chain, needs, report):
        """Source with the containers as arguments."""
        edits = _Edits(self.source)
        function = next(
            n
            for n in edits.tree.body
            if isinstance(n, ast.FunctionDef) and n.name == self.name
        )
        stores = {
            id(n)
            for n in ast.walk(function)
            if isinstance(n, ast.Attribute) and not isinstance(n.ctx, ast.Load)
        }
        inside = set()  # Attributes inside a longer chain
        for node in ast.walk(function):
            if isinstance(node, ast.Attribute) and parent_depth(node) > 1:
                inside.add(id(node.value))
        replaced = set()
        for node in ast.walk(function):
            depth = parent_depth(node)
            if depth and id(node) not in inside and id(node) not in stores:
                if depth <= len(chain):
                    edits.add(edits.start(node), edits.end(node), chain[depth - 1])
                    replaced.add(chain[depth - 1])
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == "super"
                and len(node.args) == 2
                and ast.unparse(node.args[0]) == "type(self)"
            ):
                edits.add(edits.start(node), edits.end(node), "super()")
            name = own_call(node)
            if name:
                given = {k.arg for k in node.keywords}
                if None in given:
                    continue
                wanted = needs.get(name, set()) & (self.needs | self.parameters())
                wanted -= given | {"lam_label"}
                edits.add_keywords(node, [f"{k}={k}" for k in sorted(wanted)])
        if replaced:
            report.add(
                function.lineno,
                "parent",
                f"{self.name}: self.parent replaced by {sorted(replaced)}, to check",
            )
        new = sorted(self.needs - self.parameters())
        if new:
            text = ", ".join(f"{name}=None" for name in new)
            arguments = function.args
            if arguments.kwarg:
                position = edits.start(arguments.kwarg) - 2
                edits.add(position, position, text + ", ")
            else:
                last = [*arguments.posonlyargs, *arguments.args, *arguments.kwonlyargs]
                last += [d for d in (*arguments.defaults, *arguments.kw_defaults) if d]
                if arguments.vararg:
                    last.append(arguments.vararg)
                position = max(map(edits.end, last))
                edits.add(position, position, ", " + text)
        return edits.apply()


def absolute_imports(source, package_parts):
    """Relative imports of a v1 module written as absolute ones."""
    edits = _Edits(source)
    for node in ast.walk(edits.tree):
        if isinstance(node, ast.ImportFrom) and node.level:
            base = package_parts[: len(package_parts) - node.level + 1]
            module = ".".join([*base, *(node.module or "").split(".")]).strip(".")
            start = edits.start(node)
            text = edits.data[start : edits.end(node)].decode("utf-8")
            old = r"^from\s*\.[.\s]*" + re.escape(node.module or "")
            new = re.sub(old, f"from {module}", text, count=1)
            new = re.sub(
                rf"^from {re.escape(module)}import\b", f"from {module} import", new
            )
            edits.add(start, edits.end(node), new)
    return edits.apply()


def method_package(path):
    """Module parts of the folder of a method file: pyleecan.Methods.Slot.SlotMine."""
    parts = list(path.resolve().parent.parts)
    if "Methods" in parts:
        index = len(parts) - 1 - parts[::-1].index("Methods")
        return ["pyleecan", *parts[index:]]
    return ["pyleecan", "Methods", *parts[-2:]]


def indent(source):
    """Source indented, the inside of the strings on several lines unchanged.

    (but the docstring, indented as the code).
    """
    inside = set()
    tree = ast.parse(source)
    docs = {
        n.body[0].value.lineno
        for n in ast.walk(tree)
        if isinstance(n, (ast.FunctionDef, ast.ClassDef))
        and n.body
        and isinstance(n.body[0], ast.Expr)
        and isinstance(n.body[0].value, ast.Constant)
    }
    for node in ast.walk(tree):
        if isinstance(node, (ast.Constant, ast.JoinedStr)) and hasattr(node, "lineno"):
            value = getattr(node, "value", "")
            if isinstance(node, ast.JoinedStr) or isinstance(value, (str, bytes)):
                if node.lineno not in docs:
                    inside.update(range(node.lineno + 1, node.end_lineno + 1))
    # Strings put together on several lines are code: only the triple-quoted ones
    lines = source.split("\n")
    triple = set()
    for token in tokenize.generate_tokens(io.StringIO(source).readline):
        if token.start[0] != token.end[0] and token.type not in (
            tokenize.NEWLINE,
            tokenize.NL,
        ):
            if (
                token.type == tokenize.STRING
                or "FSTRING" in tokenize.tok_name[token.type]
            ):
                triple.update(range(token.start[0] + 1, token.end[0] + 1))
    inside &= triple
    return "\n".join(
        "    " + line if line.strip() and number not in inside else line
        for number, line in enumerate(lines, 1)
    )


def rename(source, old, new):
    """Source with a name replaced (not the attributes nor the keyword arguments)."""
    edits = _Edits(source)
    for node in ast.walk(edits.tree):
        if isinstance(node, ast.Name) and node.id == old:
            edits.add(edits.start(node), edits.end(node), new)
        elif isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name == old:
            start = edits.data.index(old.encode(), edits.start(node))
            edits.add(start, start + len(old.encode()), new)
    return edits.apply()


@dataclass
class _Parts:
    """Converted module of a method, cut into pieces."""

    imports: list  # (source, names bound)
    statements: list  # (source, names bound)
    function: str = ""


def cut(source, method):
    """Cut a converted module into imports, module statements and method."""
    tree = ast.parse(source)
    lines = source.split("\n")

    def text(node):
        start = min(
            [node.lineno, *(d.lineno for d in getattr(node, "decorator_list", []))]
        )
        while start > 1 and lines[start - 2].startswith("#"):
            start -= 1
        return "\n".join(lines[start - 1 : node.end_lineno])

    parts = _Parts([], [])
    for node in tree.body:
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [a.asname or a.name.split(".")[0] for a in node.names]
            parts.imports.append((ast.unparse(node), names))
        elif isinstance(node, ast.FunctionDef) and node.name == method:
            parts.function = text(node)
        elif isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
            continue  # Docstring of the module
        elif isinstance(node, ast.If) and "__name__" in ast.unparse(node.test):
            continue
        else:
            names = [
                n.id
                for n in ast.walk(node)
                if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
            ]
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                names = [node.name]
            parts.statements.append((text(node), names))
    return parts


# ---------------------------------------------------------------------------
# Classes


class ClassConverter:
    """Conversion of a set of user classes.

    Parameters
    ----------
    csv_paths : list
        CSV files, or folders of CSV files
    methods : list
        Folders of the methods (``Methods``, or folders of it)
    package : str
        Name of the package of the result (imports between the classes)
    prefix : str
        Added to the name of the subclass of a modified pyleecan class
    migration_map : MigrationMap, optional
        Migration map (default: the one of the tool)
    v1 : dict, optional
        Reference classes of v1 (default: v1_classes.json)
    """

    def __init__(
        self,
        csv_paths,
        methods=(),
        package="",
        prefix="My",
        migration_map=None,
        v1=None,
    ):
        self.map = migration_map or MigrationMap()
        self.v1 = v1
        if v1 is None:
            self.v1 = json.loads(V1_PATH.read_text(encoding="utf-8"))
        self.package = package
        self.prefix = prefix
        self.method_roots = [Path(path) for path in methods]
        self.legacy = {}
        self.reports = {}
        for csv_path in csv_paths:
            path = Path(csv_path)
            files = sorted(path.rglob("*.csv")) if path.is_dir() else [path]
            for file in files:
                try:
                    legacy = read_class(file)
                except ValueError:
                    if not path.is_dir():
                        raise
                    continue
                self.legacy[legacy.name] = legacy
                self.reports[legacy.name] = Report(str(file))
        self.unchanged = []
        self.names = {}  # v1 name -> name of the result
        self.files = {name: self.find_methods(name) for name in self.legacy}
        for name in list(self.legacy):
            if name in self.v1 and not self.keep_changes(name):
                self.unchanged.append(name)
                del self.legacy[name]
                continue
            self.names[name] = self.prefix + name if name in self.v1 else name
        self.declare()

    def module(self, name):
        module = module_name(self.names[name], self.map.classes)
        return f"{self.package}.{module}" if self.package else module

    # --- methods
    def find_methods(self, name):
        """{method: path of its file} of a class, and "__init__"."""
        legacy, found = self.legacy[name], {}
        folders = []
        for root in self.method_roots:
            if root.name == name:
                folders.append(root)
            folders += [p for p in sorted(root.rglob(name)) if p.is_dir()]
        for method in [*legacy.methods, "__init__"]:
            for folder in folders:
                path = folder.joinpath(*method.split(".")).with_suffix(".py")
                if path.is_file():
                    found[method] = path
                    break
        return found

    def keep_changes(self, name):
        """Keep what the user changed in a pyleecan class; False if nothing."""
        legacy, v1 = self.legacy[name], self.v1[name]
        report = self.reports[name]
        properties = []
        for prop in legacy.properties:
            known = v1["properties"].get(prop["name"])
            if known is None:
                properties.append(prop)
            elif known != [prop[k] for k in ("type", "value", "min", "max")]:
                properties.append(prop)
                report.add(0, "changed", f"{prop['name']}: not as in pyleecan v1")
        for prop in set(v1["properties"]) - {p["name"] for p in legacy.properties}:
            report.add(0, "changed", f"{prop}: field of pyleecan removed, kept in v2")
        methods = []
        for method in legacy.methods:
            path = self.files[name].get(method)
            if method not in v1["methods"]:
                methods.append(method)
            elif path is not None and v1["methods"][method] != digest(path):
                methods.append(method)
                report.add(
                    0,
                    "changed",
                    f"{method}: not as in pyleecan {self.v1['VERSION']} (remove it if "
                    "you did not change it: your copy is another version)",
                )
        constants = {
            key: value
            for key, value in legacy.constants.items()
            if key != "VERSION" and v1["constants"].get(key) != value
        }
        if not (properties or methods or constants):
            return False
        legacy.properties, legacy.methods = properties, methods
        legacy.constants = constants
        self.files[name] = {
            key: path
            for key, path in self.files[name].items()
            if key in methods or (key == "__init__" and name not in self.v1)
        }
        legacy.mother = name
        report.add(
            0,
            "subclass",
            f"modified class of pyleecan: {self.prefix}{name} has your changes only. "
            f"Create {self.prefix}{name} instead of {name} in your code; pyleecan and "
            f"the files saved with v1 still create {name}.",
        )
        return True

    # --- map
    def declare(self):
        """Add the user classes to the migration map."""
        self.map.imports = dict(self.map.imports)
        self.map.classes = dict(self.map.classes)
        for name in self.legacy:
            new, module = self.names[name], self.module(name)
            self.map.mothers[new] = self.mothers(name)
            self.map.class_package[new] = module
            if new != name:
                continue  # The name is still the one of the pyleecan class
            self.map.imports[f"pyleecan.Classes.{name}"] = {
                name: {"to": f"{module}:{new}"}
            }
            parameters = [p["name"] for p in self.all_properties(name)]
            self.map.classes[name] = {
                "class": new,
                "module": module,
                "package": module,
                "mothers": self.map.mothers[new],
                "parameters": parameters,
                "renamed": {p: p.lstrip("_") for p in parameters if p[0] == "_"},
                "removed": [],
            }
        for name in self.legacy:
            for method, path in self.files[name].items():
                parts = [*method_package(path), path.stem]
                if path.stem == "__init__":
                    parts = parts[:-1]
                names = {}
                for node in ast.parse(path.read_bytes()).body:
                    if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                        names[node.name] = {"to": f"{self.module(name)}:{node.name}"}
                    elif isinstance(node, ast.Assign):
                        for target in node.targets:
                            if isinstance(target, ast.Name):
                                names[target.id] = {
                                    "to": f"{self.module(name)}:{target.id}"
                                }
                names.pop(method.rpartition(".")[2], None)
                key = ".".join(parts)
                self.map.imports[key] = {**self.map.imports.get(key, {}), **names}

    def mothers(self, name):
        """v2 names of the mother classes."""
        found = []
        mother = self.legacy[name].mother
        while mother:
            if mother in self.legacy and not (mother == name and name in self.v1):
                found.append(self.names[mother])
                mother = self.legacy[mother].mother
                continue
            if mother in self.map.classes:
                spec = self.map.classes[mother]
                found += [spec["class"], *spec["mothers"]]
            break
        return found

    def all_properties(self, name):
        """Properties in the order of the v1 constructor (own ones first)."""
        properties = list(self.legacy[name].properties)
        mother = self.legacy[name].mother
        while mother in self.legacy and mother not in self.v1:
            properties += self.legacy[mother].properties
            mother = self.legacy[mother].mother
        if mother in self.map.classes:
            known = {p["name"] for p in properties}
            properties += [
                {"name": p}
                for p in self.map.classes[mother]["parameters"]
                if p not in known
            ]
        return properties

    def class_targets(self):
        """v1 name -> (module, name) of the classes usable as types."""
        found = {
            old: self.map.class_target(spec["class"])
            for old, spec in self.map.classes.items()
        }
        for name, new in self.names.items():
            if new == name:
                found[name] = (self.module(name), new)
        return found

    # --- conversion of a class
    def base_needs(self, name):
        """{method: containers added in v2} of the pyleecan mothers of a class."""
        needs = {}
        for mother in reversed(self.map.mothers[self.names[name]]):
            for method, change in self.map.methods.get(mother, {}).items():
                added = {a for a in change.get("added", ()) if a in KNOWN_CONTAINERS}
                if added:
                    needs[method] = added
        return needs

    def convert(self, name):
        """Source of the module of a class."""
        legacy, report = self.legacy[name], self.reports[name]
        targets = self.class_targets()
        fields = _Fields(
            {k: v for k, v in targets.items() if k != name or name in self.v1},
            report,
            self.map.module,
        )
        field_lines = []
        fields.field_names = {prop["name"].lstrip("_") for prop in legacy.properties}
        for prop in legacy.properties:
            if prop["type"].strip("[]{}") == name and name not in self.v1:
                fields.classes = {**fields.classes, name: ("", self.names[name])}
            field_lines += fields.field(prop)
        fields.imports = {item for item in fields.imports if item[0]}
        base = self.base(name, fields)
        methods = self.read_methods(name, report)
        inherited = {}
        for mother in self.user_mothers(name):
            inherited.update(getattr(self, "needs", {}).get(mother, {}))
        needs = {**self.base_needs(name), **inherited}
        family = next(
            (m for m in self.map.mothers[self.names[name]] if m in PARENTS), ""
        )
        chain = PARENTS.get(family, ())
        for method in methods:
            # pyleecan gives to a method what one of the classes of the family takes
            added = self.map.added.get((family, method.name), set())
            method.needs = needs.get(method.name, set()) | (added & KNOWN_CONTAINERS)
            if method.needs:
                needs[method.name] = set(method.needs)
        changed = True
        while changed:
            changed = False
            for method in methods:
                found = method.needed_containers(chain, needs)
                if found - method.needs:
                    method.needs |= found
                    needs[method.name] = set(method.needs)
                    changed = True
        self.needs = getattr(self, "needs", {})
        self.needs[name] = needs

        imports, statements, functions = {}, [], []
        module = self.module(name)
        sources = []
        init = self.files[name].get("__init__")
        if init is not None:
            sources.append((_Method("__init__", init, method_package(init)), ""))
        sources += [(method, method.name) for method in methods]
        for method, function in sources:
            source = method.source
            if function:
                source = method.give_containers(chain, needs, report)
            source, converted = convert_source(
                source, self.map, str(method.path), known={"self": self.names[name]}
            )
            for item in converted.todo:
                message = f"{method.path.name}:{item['line']}: {item['message']}"
                report.add(item["line"], item["kind"], message)
            report.changes += converted.changes
            parts = cut(source, function)
            self.place(parts, module, imports, statements, functions, report, method)
        return self.assemble(
            name, base, fields, field_lines, imports, statements, functions
        )

    def user_mothers(self, name):
        mother = self.legacy[name].mother
        while mother in self.legacy and mother not in self.v1:
            yield mother
            mother = self.legacy[mother].mother

    def base(self, name, fields):
        mother = self.legacy[name].mother
        if not mother:
            return fields.use("PyleecanModel")
        return fields.class_type(mother, {"name": "mother class"})

    def read_methods(self, name, report):
        methods = []
        for method in self.legacy[name].methods:
            path = self.files[name].get(method)
            if path is None:
                report.add(0, "method", f"{method}: file not found in --methods")
                continue
            read = _Method(method, path, method_package(path))
            if read.function is None:
                report.add(0, "method", f"{method}: no function of this name in {path}")
                continue
            methods.append(read)
        return methods

    def place(self, parts, module, imports, statements, functions, report, method):
        """Put the pieces of a method module in the module of the class."""
        local = []
        taken = {n: text for text, names in statements for n in names}
        source = parts.function
        for text, names in parts.imports:
            node = ast.parse(text).body[0]
            if isinstance(node, ast.ImportFrom) and node.module == module:
                kept = [a for a in node.names if a.asname and a.asname != a.name]
                if kept:
                    report.add(0, "import", f"{method.path.name}: {text}")
                continue
            for alias, bound in zip(node.names, names, strict=True):
                item = f"{alias.name} as {alias.asname}" if alias.asname else alias.name
                if isinstance(node, ast.ImportFrom):
                    line = f"from {node.module} import {item}"
                else:
                    line = f"import {item}"
                own = self.package and (getattr(node, "module", "") or "").startswith(
                    self.package + "."
                )
                shadow = hasattr(builtins, bound)
                if source and (
                    own or shadow or imports.get(bound, line) != line or bound in taken
                ):
                    local.append(line)
                else:
                    imports[bound] = line
        for part_text, part_names in parts.statements:
            text, names = part_text, part_names  # Renamed below if a name is taken
            if any(text == known for known, _ in statements):
                continue
            for bound in names:
                if bound in taken:
                    new = f"_{method.name}_{bound}"
                    text = rename(text, bound, new)
                    source = rename(source, bound, new) if source else source
                    names = [new if n == bound else n for n in names]
            statements.append((text, names))
            taken.update(dict.fromkeys(names, text))
        if source:
            functions.append(insert_imports(source, local))

    def assemble(self, name, base, fields, field_lines, imports, statements, functions):
        legacy, own = self.legacy[name], self.package.split(".")[0]
        constants = []
        for key, source in legacy.constants.items():
            if key != "VERSION":
                value = source
                try:
                    ast.parse(value, mode="eval")
                except SyntaxError:
                    value = repr(value)
                constants.append(f"{key}: {fields.use('ClassVar')} = {value}")
        lines = {f"import {module}" for module in fields.modules}
        by_module = {}
        for module, item in fields.imports:
            by_module.setdefault(module, set()).add(item)
        for line in imports.values():
            if line.startswith("from "):
                module, _, item = line[5:].partition(" import ")
                by_module.setdefault(module, set()).add(item)
            else:
                lines.add(line)
        lines |= {
            f"from {module} import {', '.join(sorted(items))}"
            for module, items in by_module.items()
        }
        lines = sorted(
            lines,
            key=lambda line: (line.split()[1].split(".")[0] in ("pyleecan", own), line),
        )
        out = [
            "from __future__ import annotations\n",
            "\n".join(lines) + "\n\n",
        ]
        # The errors and constants used by the class before it, the rest too
        out += [text + "\n\n" for text, _ in statements]
        out.append(f"class {self.names[name]}({base}):")
        doc = class_docstring(legacy.desc or self.names[name], fields.section)
        out += ["    " + line if line else "" for line in doc]
        body = [*constants, *([""] if constants else [])]
        body += field_lines
        out.append("")
        out += ["    " + line if line else "" for line in body]
        for function in functions:
            out += ["", indent(function)]
        source = "\n".join(out).rstrip() + "\n"
        ast.parse(source)
        return source

    def order(self):
        """User classes, the mothers first."""
        ordered = []

        def visit(name):
            mother = self.legacy[name].mother
            if mother in self.legacy and mother != name:
                visit(mother)
            if name not in ordered:
                ordered.append(name)

        for name in self.legacy:
            visit(name)
        return ordered

    def run(self):
        """{file name: source} of the package."""
        files = {}
        ordered = self.order()
        for name in ordered:
            files[self.module(name).rpartition(".")[2] + ".py"] = self.convert(name)
        if self.package:
            # All the classes known by their name (files loaded)
            files["__init__.py"] = "".join(
                f"from {self.module(name)} import {self.names[name]}\n"
                for name in ordered
            )
        return files


KNOWN_CONTAINERS = {
    "lam",
    "lam_label",
    "machine",
    "output",
    "winding",
    "simu",
    "xoutput",
    "hole",
    "slot",
}


def insert_imports(source, lines):
    """Function with imports at its start, after its docstring."""
    if not lines:
        return source
    tree = ast.parse(source)
    function = tree.body[-1]
    first = function.body[0]
    text = source.split("\n")
    is_doc = isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant)
    row = first.end_lineno if is_doc else first.lineno - 1
    if first.lineno == function.lineno:  # def f(self): return 1
        head = source[: source.rindex(text[-1][first.col_offset :])].rstrip()
        rest = text[first.lineno - 1][first.col_offset :]
        return "\n".join([head, *(f"    {line}" for line in lines), f"    {rest}"])
    pad = " " * first.col_offset
    return "\n".join([*text[:row], *(pad + line for line in lines), *text[row:]])


def digest(path):
    """Short digest of a method file."""
    text = path.read_bytes().decode("utf-8", errors="replace")
    return hashlib.sha1(method_digest(text).encode()).hexdigest()[:12]


def convert_classes(
    csv_paths, methods=(), output=None, package=None, prefix="My", **kw
):
    """Convert user classes and write their modules.

    Returns
    -------
    files : dict
        {file name: source}
    converter : ClassConverter
        With the reports (``reports``) and the unchanged classes (``unchanged``)
    """
    if package is None:
        package = Path(output).name if output else ""
    converter = ClassConverter(csv_paths, methods, package, prefix, **kw)
    files = converter.run()
    if output:
        folder = Path(output)
        folder.mkdir(parents=True, exist_ok=True)
        for file, source in files.items():
            (folder / file).write_text(source, encoding="utf-8", newline="\n")
    return files, converter
