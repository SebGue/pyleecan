"""Convert user code (scripts, functions, tests, notebooks) from pyleecan v1 to v2.

Without AI, from ``migration_map.json``. Only the text that changes is edited (the
comments and the layout of the rest are kept). What cannot be converted safely is
reported, never guessed: the report is the work list of a person or of an AI agent
(see ``GUIDE.md``).

Converted:

- imports of the classes, functions, errors, constants, GUI modules, SciDataTool;
- renamed classes; functions that became methods;
- classes loaded by ``import_class("pyleecan.Classes", "Slot")``: an import;
- positional arguments of the constructors (keyword-only in v2), ``init_dict=``;
- container arguments whose value is in the call: ``machine.stator.slot.comp_surface()``
  -> ``machine.stator.slot.comp_surface(lam=machine.stator)``;
- module names in strings (``mock.patch("pyleecan.Classes...")``);
- folders of the library: ``join(DATA_DIR, "Machine", ...)``; a file of the library:
  ``library_path("machine", "X.json")`` (subfolders by type in v2);
- ``needed`` of the drafts of v2 (removed: the fields are typed after the complete object):
  ``needed(lam.slot, "slot")`` -> ``lam.slot``, ``lam.needed_slot()`` -> ``lam.slot``.
"""

from typing import ClassVar

import ast
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

MAP_PATH = Path(__file__).with_name("migration_map.json")
TODO = "MIGRATION (pyleecan v2)"
FILE_TODO = {
    "pkl": "does not load in v2: save it again as .json with v1",
    ".h5": "convert it (pyleecan-migrate files) and load the .json",
}
"""What to do with a file of v1 named in the code, by extension (last 3 characters)"""

CONTAINER_FIELDS = {
    # field -> (argument given to the methods of the object of this field, base classes
    # of the objects it holds)
    "slot": ("lam", ("Slot",)),
    "hole": ("lam", ("Hole",)),
    "axial_vent": ("lam", ("Hole",)),
    "winding": ("lam", ("Winding",)),
    "conductor": ("winding", ("Conductor",)),
    "end_winding": ("winding", ("EndWinding",)),
    "bore": ("lam", ("Bore",)),
    "yoke": ("lam", ("Bore",)),
    "notch": ("lam", ("Notch",)),
    "skew": ("lam", ("Skew",)),
    "stator": ("machine", ("Lamination",)),
    "rotor": ("machine", ("Lamination",)),
    "frame": ("machine", ("Frame",)),
    "elec": ("output", ("OutElec",)),
    "mag": ("output", ("OutMag",)),
    "loss": ("output", ("OutLoss",)),
}
"""Fields whose owner is the container of the object: ``owner.slot.method(lam=owner)``"""

NEEDED_MODULE = "pyleecan._core.check"
"""Module of ``needed(value, name)`` in the drafts of v2 (removed)"""

NEEDED_METHODS = {
    **{
        f"needed_{name}": name
        for name in (
            "slot",
            "winding",
            "conductor",
            "magnet",
            "point_ref",
            "alpha",
            "mag",
            "axes",
            "values",
            "OP",
            "machine",
            "mesh",
        )
    },  # fmt: skip
    "needed_pole_pair_number": "get_pole_pair_number()",
}
"""Methods ``needed_*()`` of the drafts of v2 (removed) -> what replaces them"""

ATOMS = (ast.Name, ast.Attribute, ast.Subscript, ast.Call, ast.Constant)
"""Expressions written without parentheses in place of a call"""


@dataclass
class Report:
    """Result of the conversion of a file."""

    path: str = ""
    changes: int = 0
    todo: list = field(default_factory=list)

    def add(self, line, kind, message):
        self.todo.append({"line": line, "kind": kind, "message": message})


class MigrationMap:
    """The migration map and the paths of the target layout.

    Parameters
    ----------
    data : dict
        Content of migration_map.json
    paths : dict, optional
        {v2 module: module of the target}, to test the conversion on another
        layout (default: the v2 layout)
    """

    def __init__(self, data=None, paths=None):
        if data is None:
            data = json.loads(MAP_PATH.read_text(encoding="utf-8"))
        self.imports = data["imports"]
        self.modules = data["modules"]
        self.classes = data["classes"]
        self.methods = data["methods"]
        self.paths = paths or {}
        self.mothers = {
            spec["class"]: spec["mothers"] for spec in data["classes"].values()
        }
        self.class_package = {
            spec["class"]: spec["package"] for spec in data["classes"].values()
        }
        # field renamed -> {v2 class: new name} (attributes of the known objects)
        self.renamed_fields = {}
        for spec in data["classes"].values():
            for old, new in spec["renamed"].items():
                if not old.startswith("_"):  # Private fields: not used by the scripts
                    self.renamed_fields.setdefault(old, {})[spec["class"]] = new
        # field renamed -> v2 classes keeping a field of this name
        self.kept_fields = {
            name: sorted(
                spec["class"]
                for spec in data["classes"].values()
                if name in spec["parameters"] and name not in spec["renamed"]
            )
            for name in self.renamed_fields
        }
        # (base class, method) -> container arguments added in its family
        self.added = {}
        for name, methods in self.methods.items():
            for base in (name, *self.mothers[name]):
                for method, change in methods.items():
                    if change.get("added"):
                        self.added.setdefault((base, method), set()).update(
                            change["added"]
                        )
        self.container_methods = {method for _, method in self.added}
        # method -> containers added in a class having it (for an unknown object)
        self.possible = {}
        for methods in self.methods.values():
            for method, change in methods.items():
                needed = set(change.get("added", ())) - {"lam_label"}
                needed -= self.OPTIONAL.get(method, set())
                self.possible.setdefault(method, set()).update(needed)

    OPTIONAL: ClassVar[dict[str, set[str]]] = {"run": {"output", "simu", "xoutput"}, "plot": {"machine"}}
    """Containers that a script does not need to give (a simulation builds its
    output)"""

    def module(self, module):
        """Module of the target layout."""
        return self.paths.get(module, module)

    def class_target(self, name):
        """(module, name) to import a v2 class."""
        return self.module(self.class_package[name]), name


class _Converter:
    def __init__(self, source, migration_map, path="", known=None):
        self.map = migration_map
        self.known = known or {}  # variable -> v2 class
        self.source = source
        self.data = source.encode("utf-8")
        self.tree = ast.parse(source)
        self.report = Report(path)
        self.edits = []  # (start, end, text)
        self.converted = set()  # Calls already converted
        self.offsets = [0]
        for index, value in enumerate(self.data):
            if value == 10:
                self.offsets.append(index + 1)
        self.renamed = {}  # local name -> new local name
        self.methods = {}  # local name of a function -> its method spec
        self.classes = {}  # local name -> v1 class name
        self.new_imports = set()  # (module, name) needed by the methods
        self.done = set()  # Nodes already converted
        self.drop_loader = False  # import_class is not used any more
        self.uses_pyleecan = "pyleecan" in source or "SciDataTool" in source
        self.needed = self.needed_names()  # Local names of needed()
        self.parents = {
            child: node
            for node in ast.walk(self.tree)
            for child in ast.iter_child_nodes(node)
        }

    # --- edits
    def start(self, node):
        return self.offsets[node.lineno - 1] + node.col_offset

    def end(self, node):
        return self.offsets[node.end_lineno - 1] + node.end_col_offset

    def text(self, node):
        return self.data[self.start(node) : self.end(node)].decode("utf-8")

    def edit(self, start, end, text):
        self.edits.append((start, end, text))
        self.report.changes += 1

    def todo(self, node, kind, message):
        self.report.add(node.lineno, kind, message)

    # --- imports
    def convert_import_from(self, node):
        module = node.module or ""
        if node.level or module.split(".")[0] not in ("pyleecan", "SciDataTool"):
            return
        if module in ("pyleecan.definitions", "pyleecan"):
            return
        if module == NEEDED_MODULE:
            self.convert_needed_import(node)
            return
        names = self.map.imports.get(module, {})
        lines = {}  # new module -> [name as asname]
        kept, notes, constants = [], [], []
        for alias in node.names:
            local = alias.asname or alias.name
            spec = names.get(alias.name)
            if alias.name == "import_class" and self.drop_loader:
                continue
            if alias.name == "*" and self.star_import(module, lines):
                continue
            if spec is None and f"{module}.{alias.name}" in self.map.modules:
                new = self.map.module(self.map.modules[f"{module}.{alias.name}"])
                package, _, name = new.rpartition(".")
                lines.setdefault(package, []).append(
                    name if name == local else f"{name} as {local}"
                )
            elif spec is None and module in self.map.modules:
                new = self.map.module(self.map.modules[module])
                lines.setdefault(new, []).append(
                    alias.name + (f" as {alias.asname}" if alias.asname else "")
                )
            elif spec is None:
                if alias.name == "*" and names:
                    self.todo(
                        node, "import", f"import the names used instead of {module}.*"
                    )
                else:
                    self.todo(
                        node, "import", f"{module}.{alias.name}: not in the v1 map"
                    )
                kept.append(alias)
            elif "to" in spec:
                new_module, _, name = spec["to"].partition(":")
                if name == local or alias.asname:
                    item = name if name == local else f"{name} as {local}"
                elif self.is_free(name):
                    item = name
                    self.renamed[local] = name
                else:
                    item = f"{name} as {local}"
                lines.setdefault(self.map.module(new_module), []).append(item)
                if module.startswith(("pyleecan.Classes.", "SciDataTool")):
                    if alias.name in self.map.classes:
                        self.classes[local] = alias.name
            elif "method" in spec:
                self.methods[local] = spec
                owner = spec["method"].partition(".")[0]
                if spec["static"]:
                    if "module" in spec:
                        lines.setdefault(self.map.module(spec["module"]), []).append(
                            owner
                        )
                    else:
                        self.new_imports.add(self.map.class_target(owner))
            elif "class_constant" in spec:
                owner, _, constant = spec["class_constant"].partition(".")
                self.new_imports.add(self.map.class_target(owner))
                self.renamed[local] = f"{owner}.{constant}"
            elif "value" in spec:  # Constant of the v1 methods
                constants.append(f"{local} = {spec['value']}")
            else:
                notes.append(
                    f"# {TODO}: {module}.{alias.name} removed, {spec['removed']}"
                )
                self.todo(node, "removed", f"{module}.{alias.name}: {spec['removed']}")
        statements = [
            f"from {new} import {', '.join(dict.fromkeys(items))}"
            for new, items in lines.items()
        ]
        if kept:
            items = [a.name + (f" as {a.asname}" if a.asname else "") for a in kept]
            statements.append(f"from {module} import {', '.join(items)}")
        statements += constants
        if notes or not statements:
            block = getattr(self.parents.get(node), "body", [])
            if not statements and len(block) == 1:
                statements.append("pass")
        indent = " " * node.col_offset
        lines_out = notes + statements
        start, end = self.start(node), self.end(node)
        if not lines_out:  # Nothing left (methods only): the whole line
            line_end = self.data.find(b"\n", end)
            line_end = len(self.data) if line_end < 0 else line_end + 1
            if not self.data[end:line_end].strip():
                start, end = start - node.col_offset, line_end
        self.edit(start, end, ("\n" + indent).join(lines_out))

    def convert_needed_import(self, node):
        """Import of needed (drafts of v2): removed, the other names kept."""
        kept = [a for a in node.names if a.name != "needed"]
        if len(kept) == len(node.names):
            return
        start, end = self.start(node), self.end(node)
        if kept:
            items = [a.name + (f" as {a.asname}" if a.asname else "") for a in kept]
            self.edit(start, end, f"from {NEEDED_MODULE} import {', '.join(items)}")
            return
        block = getattr(self.parents.get(node), "body", [])
        line_end = self.data.find(b"\n", end)
        line_end = len(self.data) if line_end < 0 else line_end + 1
        if len(block) == 1:
            self.edit(start, end, "pass")
        elif not self.data[end:line_end].strip():
            self.edit(start - node.col_offset, line_end, "")
        else:
            self.edit(start, end, "pass")

    def needed_names(self):
        """Local names of needed: imported from its module, or left unbound by a pass."""
        names = {
            alias.asname or alias.name
            for node in ast.walk(self.tree)
            if isinstance(node, ast.ImportFrom) and node.module == NEEDED_MODULE
            for alias in node.names
            if alias.name == "needed"
        }
        bound = (
            {
                target.id
                for node in ast.walk(self.tree)
                if isinstance(node, (ast.Assign, ast.AnnAssign, ast.For, ast.With))
                for target in ast.walk(node)
                if isinstance(target, ast.Name) and isinstance(target.ctx, ast.Store)
            }
            | {
                node.name
                for node in ast.walk(self.tree)
                if isinstance(node, (ast.FunctionDef, ast.ClassDef))
            }
            | {
                alias.asname or alias.name.split(".")[0]
                for node in ast.walk(self.tree)
                if isinstance(node, (ast.Import, ast.ImportFrom))
                for alias in node.names
            }
        )
        if "needed" not in bound and "pyleecan" in self.source:
            names.add("needed")  # Import removed by a previous pass
        return names

    def convert_needed(self, node):
        """needed(value, "name") -> value; obj.needed_x() -> obj.x. True if converted."""
        func = node.func
        if isinstance(func, ast.Name) and func.id in self.needed:
            if len(node.args) != 2 or node.keywords:
                return False
            value = node.args[0]
            text = self.text(value)
            if not isinstance(value, ATOMS) or "\n" in text:
                text = f"({text})"
            self.edit(self.start(node), self.end(node), text)
            return True
        if (
            isinstance(func, ast.Attribute)
            and func.attr in NEEDED_METHODS
            and not node.args
            and not node.keywords
            and self.uses_pyleecan
        ):
            start = self.end(func.value)
            self.edit(start, self.end(node), "." + NEEDED_METHODS[func.attr])
            return True
        return False

    def star_import(self, module, lines):
        """Names used of a star import of classes or errors; True if converted."""
        if module == "pyleecan.Classes.import_all":
            names = {
                name: {"to": f"{spec['package']}:{spec['class']}"}
                for name, spec in self.map.classes.items()
            }
        elif module in self.map.imports and module.startswith(
            ("pyleecan.Classes.", "pyleecan.Methods.", "pyleecan.Functions.")
        ):
            names = self.map.imports[module]
        else:
            return False
        used = {n.id for n in ast.walk(self.tree) if isinstance(n, ast.Name)}
        bound = {
            alias.asname or alias.name
            for n in ast.walk(self.tree)
            if isinstance(n, (ast.Import, ast.ImportFrom))
            for alias in n.names
        }
        for name in sorted(used - bound):
            spec = names.get(name, {})
            if "to" in spec:
                new_module, _, new = spec["to"].partition(":")
                item = new if new == name else f"{new} as {name}"
                lines.setdefault(self.map.module(new_module), []).append(item)
                if name in self.map.classes:
                    self.classes[name] = name
        return True

    def convert_import(self, node):
        for alias in node.names:
            name = alias.name
            if name.split(".")[0] not in ("pyleecan", "SciDataTool") or "." not in name:
                continue
            if name == "pyleecan.definitions":
                continue
            self.todo(
                node, "import", f"import {name}: write it as 'from ... import ...'"
            )

    def is_free(self, name):
        """True when a name is not used by the module yet."""
        return not any(
            (isinstance(n, ast.Name) and n.id == name)
            or (isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == name)
            or (isinstance(n, ast.alias) and (n.asname or n.name) == name)
            for n in ast.walk(self.tree)
        )

    # --- import_class("pyleecan.Classes", "Slot")
    def convert_class_loads(self):
        """Classes loaded by name, written as imports."""
        loads, others = [], 0
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Name) and node.id == "import_class":
                call = self.parents.get(node)
                assign = self.parents.get(call)
                if (
                    isinstance(call, ast.Call)
                    and call.func is node
                    and isinstance(assign, ast.Assign)
                    and len(assign.targets) == 1
                    and isinstance(assign.targets[0], ast.Name)
                    and len(call.args) == 2
                    and not call.keywords
                    and all(isinstance(a, ast.Constant) for a in call.args)
                    and call.args[0].value == "pyleecan.Classes"
                    and call.args[1].value in self.map.classes
                ):
                    loads.append((assign, call))
                else:
                    others += 1
        for assign, call in loads:
            local, old = assign.targets[0].id, call.args[1].value
            module, name = self.map.class_target(self.map.classes[old]["class"])
            item = name if name == local else f"{name} as {local}"
            self.edit(
                self.start(assign), self.end(assign), f"from {module} import {item}"
            )
            self.classes[local] = old
            self.done.update(ast.walk(assign))
        self.drop_loader = bool(loads) and not others

    # --- names, calls
    def convert_name(self, node):
        new = self.renamed.get(node.id)
        if new and isinstance(node.ctx, ast.Load):
            self.edit(self.start(node), self.end(node), new)
        elif node.id in self.methods and not self.is_called(node):
            spec = self.methods[node.id]
            if spec["static"]:
                self.edit(self.start(node), self.end(node), spec["method"])
            else:
                self.todo(node, "method", f"{node.id} is the method {spec['method']}")

    def is_called(self, node):
        parent = self.parents.get(node)
        return isinstance(parent, ast.Call) and parent.func is node

    def convert_library_path(self, node):
        """join(DATA_DIR, "Machine", ...): folders of the library in lowercase.

        A file of the library is in a subfolder of its type in v2:
        join(DATA_DIR, "Machine", "X.json") -> library_path("machine", "X.json").
        """
        if len(node.args) < 2:
            return
        root, folder = node.args[:2]
        if (
            isinstance(root, ast.Name)
            and root.id == "DATA_DIR"
            and isinstance(folder, ast.Constant)
            and folder.value in ("Machine", "Material")
        ):
            text = self.text(folder)
            if len(node.args) == 3 and not node.keywords:
                file_name = self.text(node.args[2])
                self.edit(
                    self.start(node),
                    self.end(node),
                    f"library_path({text.lower()}, {file_name})",
                )
                self.new_imports.add(("pyleecan", "library_path"))
                return
            self.edit(self.start(folder), self.end(folder), text.lower())

    def convert_call(self, node):
        if self.convert_needed(node):
            return
        if getattr(node.func, "id", getattr(node.func, "attr", None)) == "join":
            self.convert_library_path(node)
        if isinstance(node.func, ast.Name):
            name = node.func.id
            if name in self.methods:
                self.convert_function_call(node, self.methods[name])
            elif name in self.classes:
                self.convert_constructor(node, self.map.classes[self.classes[name]])
        elif isinstance(node.func, ast.Attribute):
            self.convert_method_call(node)

    def convert_function_call(self, node, spec):
        if spec["static"]:
            self.edit(self.start(node.func), self.end(node.func), spec["method"])
            return
        index = spec["self"]
        method = spec["method"].partition(".")[2]
        if index == 0 and "module" not in spec and node.func.id != method:
            # n2dqh_DataFreq(data) -> DataFreq.n2dqh(data): the method of this class,
            # whatever the class of the object
            self.new_imports.add(
                self.map.class_target(spec["method"].partition(".")[0])
            )
            self.edit(self.start(node.func), self.end(node.func), spec["method"])
            return
        starred = any(isinstance(a, ast.Starred) for a in node.args)
        if starred or len(node.args) <= index:
            self.todo(node, "method", f"call the method {spec['method']} on its object")
            return
        owner = node.args[index]
        text = self.text(owner)
        if not isinstance(owner, (ast.Name, ast.Attribute, ast.Call, ast.Subscript)):
            text = f"({text})"
        if index == 0:
            following = [*node.args[1:], *node.keywords]
            if following:
                end = min(self.start(n) for n in following)
            else:
                end = self.end(node) - 1
            self.edit(self.start(node), end, f"{text}.{method}(")
        else:
            previous = node.args[index - 1]
            self.edit(self.start(node.func), self.end(node.func), f"{text}.{method}")
            self.edit(self.end(previous), self.end(owner), "")

    def convert_constructor(self, node, spec):
        if spec.get("note"):  # A class whose use changed (not only its name)
            self.todo(node, "constructor", spec["note"])
        parameters = spec["parameters"]
        if any(isinstance(a, ast.Starred) for a in node.args) or len(node.args) > len(
            parameters
        ):
            self.todo(
                node, "constructor", f"{spec['class']}: keyword-only arguments in v2"
            )
            return
        for argument, parameter in zip(node.args, parameters, strict=False):
            name = spec["renamed"].get(parameter, parameter)
            position = self.argument_start(node, argument)
            self.edit(position, position, f"{name}=")
        for keyword in node.keywords:
            if keyword.arg == "init_dict":
                source = keyword.value
                if (
                    len(node.keywords) == 1
                    and not node.args
                    and isinstance(source, ast.Call)
                    and isinstance(source.func, ast.Attribute)
                    and source.func.attr == "as_dict"
                ):  # Class(init_dict=obj.as_dict()): the class called, not obj's
                    obj = self.text(source.func.value)
                    self.converted.add(source)
                    self.edit(
                        self.end(node.func), self.end(node), f".from_object({obj})"
                    )
                elif len(node.keywords) == 1 and not node.args:  # Saved data
                    self.edit(self.start(node.func), self.end(node.func), "load")
                    self.edit(self.start(keyword), self.start(keyword.value), "")
                    self.new_imports.add(("pyleecan", "load"))
                else:
                    self.todo(
                        node,
                        "constructor",
                        "init_dict= with other arguments: load(data)",
                    )
            elif keyword.arg == "init_str":
                self.todo(node, "constructor", "init_str=: use pyleecan.load(path)")
            elif keyword.arg in spec["renamed"]:
                start = self.start(keyword)
                self.edit(start, start + len(keyword.arg), spec["renamed"][keyword.arg])
            elif keyword.arg in spec["removed"]:
                self.todo(node, "constructor", f"{spec['class']}.{keyword.arg} removed")

    def argument_start(self, call, argument):
        """Start of an argument, its parentheses included."""
        index = call.args.index(argument)
        previous = self.end(call.args[index - 1] if index else call.func)
        # Comments hidden: they can hold "(" or ","
        gap = re.sub(
            rb"#[^\n]*",
            lambda match: b" " * len(match.group(0)),
            self.data[previous : self.start(argument)],
        )
        opening = gap.index(b"," if index else b"(") + 1
        blank = len(gap[opening:]) - len(gap[opening:].lstrip())
        return previous + opening + blank

    def convert_method_call(self, node):
        method = node.func.attr
        if method == "get_logger" and not node.args:
            self.todo(
                node,
                "logger",
                "get_logger(obj) of pyleecan instead of obj.get_logger()",
            )
            return
        if method in ("copy", "compare"):
            self.convert_copy(node)
            return
        if method == "as_dict" and self.uses_pyleecan and node not in self.converted:
            self.todo(
                node,
                "as_dict",
                "as_dict: model_copy(deep=True) to copy, model_dump() to read the values,"
                " save to write a file",
            )
            return
        if method not in self.map.container_methods:
            return
        if any(k.arg in (None, "lam", "machine", "output") for k in node.keywords):
            return
        owner = node.func.value
        if isinstance(owner, ast.Name) and owner.id in self.classes and node.args:
            owner = node.args[0]  # Class.method(lam.slot, ...)
        if isinstance(owner, ast.Subscript):  # lam.hole[0].method()
            owner = owner.value
        if isinstance(owner, ast.Attribute) and owner.attr in CONTAINER_FIELDS:
            bases = CONTAINER_FIELDS[owner.attr][1]
            added = set().union(
                *(self.map.added.get((b, method), set()) for b in bases)
            )
            found = self.containers(owner, added)
            if found:
                self.add_keyword(node, ", ".join(f"{k}={v}" for k, v in found.items()))
            missing = added - set(found) - {"lam_label"}
            missing -= self.map.OPTIONAL.get(method, set())
            needed = CONTAINER_FIELDS[owner.attr][0]
            if needed in missing:
                self.todo(node, "container", f"give {needed}= to {method}")
            return
        if not isinstance(owner, ast.Name) or owner.id not in self.known_objects():
            if self.uses_pyleecan and not isinstance(owner, ast.Call):
                arguments = sorted(self.map.possible.get(method, ()))
                if arguments:
                    self.todo(
                        node,
                        "maybe",
                        f"{method}: on a pyleecan object, may need {arguments}",
                    )
            return
        classes = self.known_objects()[owner.id]
        change = self.change(classes, method)
        if change:
            self.todo(
                node, "container", f"{method} of {classes} takes {change}: give it"
            )

    def convert_copy(self, node):
        """obj.copy() and obj.compare(other) of a pyleecan object."""
        owner = node.func.value
        if isinstance(owner, ast.Subscript):  # lam.hole[0].copy()
            owner = owner.value
        known = (isinstance(owner, ast.Name) and owner.id in self.known_objects()) or (
            isinstance(owner, ast.Attribute) and owner.attr in CONTAINER_FIELDS
        )
        if node.func.attr == "compare":
            if known:
                self.todo(node, "compare", "compare does not exist: use == or !=")
        elif node.args or node.keywords:
            return
        elif known:
            start = self.end(node.func.value)
            self.edit(start, self.end(node), ".model_copy(deep=True)")
        elif self.uses_pyleecan and isinstance(owner, (ast.Name, ast.Attribute)):
            self.todo(
                node, "maybe", "copy: model_copy(deep=True) if it is a pyleecan object"
            )

    def containers(self, owner, added):
        """Container arguments found in ``machine.rotor.skew``: {argument: source}."""
        found = {}
        while isinstance(owner, ast.Attribute) and owner.attr in CONTAINER_FIELDS:
            argument = CONTAINER_FIELDS[owner.attr][0]
            owner = owner.value
            if not self.is_simple(owner):
                break
            if argument in added:
                found.setdefault(argument, self.text(owner))
            if isinstance(owner, ast.Subscript):
                owner = owner.value
        return found

    def change(self, class_name, method):
        """Container arguments added to a method of a class (or of its mothers)."""
        for name in (class_name, *self.map.mothers[class_name]):
            change = self.map.methods.get(name, {}).get(method)
            if change is not None:
                optional = self.map.OPTIONAL.get(method, set())
                return sorted(set(change.get("added", ())) - {"lam_label"} - optional)
        return []

    def known_objects(self):
        """Local variables built from a pyleecan class: {variable: class}."""
        if not hasattr(self, "_objects"):
            self._objects = dict(self.known)
            for node in ast.walk(self.tree):
                if (
                    isinstance(node, ast.Assign)
                    and isinstance(node.value, ast.Call)
                    and isinstance(node.value.func, ast.Name)
                    and node.value.func.id in self.classes
                ):
                    name = self.map.classes[self.classes[node.value.func.id]]["class"]
                    for item in node.targets:
                        if isinstance(item, ast.Name):
                            self._objects[item.id] = name
        return self._objects

    @staticmethod
    def is_simple(node):
        """Name, attribute or constant index: can be written twice."""
        while isinstance(node, (ast.Attribute, ast.Subscript)):
            if isinstance(node, ast.Subscript) and not isinstance(
                node.slice, (ast.Constant, ast.Name)
            ):
                return False
            node = node.value
        return isinstance(node, ast.Name)

    def add_keyword(self, node, text):
        arguments = [*node.args, *node.keywords]
        if arguments:
            last = max(arguments, key=self.end)
            self.edit(self.end(last), self.end(last), f", {text}")
        else:
            self.edit(self.end(node) - 1, self.end(node) - 1, text)

    def convert_attribute(self, node):
        if node.attr == "parent" and isinstance(node.ctx, (ast.Load, ast.Store)):
            self.todo(
                node, "parent", "no parent links: pass the container as an argument"
            )
        elif node.attr in self.map.renamed_fields:
            owner = node.value
            classes = self.map.renamed_fields[node.attr]
            known = isinstance(owner, ast.Name) and self.known_objects().get(owner.id)
            if known in classes:  # Object of a class whose field was renamed
                end = self.end(node)
                self.edit(end - len(node.attr), end, classes[known])
            elif not known:
                kept = self.map.kept_fields[node.attr]
                self.todo(
                    node,
                    "attribute",
                    f"{node.attr} renamed {', '.join(sorted(set(classes.values())))} in "
                    f"{', '.join(sorted(classes))}"
                    + (f" (unchanged in {', '.join(kept)})" if kept else "")
                    + f": {self.text(owner)}.{node.attr} to check",
                )

    def convert_constant(self, node):
        value = node.value
        if not isinstance(value, str) or not value.startswith(
            ("pyleecan.", "SciDataTool.")
        ):
            if isinstance(value, str) and re.search(r"\.(pkl|h5)$", value):
                self.todo(node, "file", f"{value}: {FILE_TODO[value[-3:]]}")
            return
        new = self.string_target(value)
        if new is None:
            if value.startswith(
                ("pyleecan.Classes", "pyleecan.Functions", "pyleecan.Methods")
            ):
                self.todo(node, "string", f"v1 module name in a string: {value}")
            return
        text = self.text(node)
        if value in text and new != value:
            self.edit(self.start(node), self.end(node), text.replace(value, new))

    def string_target(self, value):
        """v2 name of a module, or of a name of a module, written in a string."""
        parts = value.split(".")
        for size in range(len(parts), 1, -1):
            module, rest = ".".join(parts[:size]), parts[size:]
            if module in self.map.modules:
                return ".".join([self.map.module(self.map.modules[module]), *rest])
            if module in self.map.imports:
                if not rest:
                    name = parts[size - 1]
                    spec = self.map.imports[module].get(name)
                    if spec and "to" in spec:
                        return self.map.module(spec["to"].partition(":")[0])
                    return None
                spec = self.map.imports[module].get(rest[0])
                if spec and "to" in spec:
                    new_module, _, name = spec["to"].partition(":")
                    return ".".join([self.map.module(new_module), name, *rest[1:]])
                return None
        return None

    # --- run
    def run(self):
        nodes = sorted(
            (n for n in ast.walk(self.tree) if hasattr(n, "lineno")),
            key=lambda n: (n.lineno, n.col_offset),
        )
        self.convert_class_loads()
        nodes = [node for node in nodes if node not in self.done]
        for node in nodes:
            if isinstance(node, ast.ImportFrom):
                self.convert_import_from(node)
            elif isinstance(node, ast.Import):
                self.convert_import(node)
        for node in nodes:
            if isinstance(node, ast.Call):
                self.convert_call(node)
            elif isinstance(node, ast.Name):
                self.convert_name(node)
            elif isinstance(node, ast.Attribute):
                self.convert_attribute(node)
            elif isinstance(node, ast.Constant):
                self.convert_constant(node)
        self.add_imports()
        return self.apply(), self.report

    def add_imports(self):
        """Imports of the classes holding the former functions and constants."""
        imported = {
            local
            for local, name in self.classes.items()
            if self.renamed.get(local, local) == name
        }
        needed = [(m, n) for m, n in sorted(self.new_imports) if n not in imported]
        if not needed:
            return
        first = next(
            (
                n
                for n in self.tree.body
                if isinstance(n, (ast.Import, ast.ImportFrom))
                and getattr(n, "module", "") != "__future__"
            ),
            None,
        )
        text = "".join(f"from {module} import {name}\n" for module, name in needed)
        position = self.start(first) if first is not None else 0
        self.edits.append((position, position, text))

    def apply(self):
        data = self.data
        # Insertions before the replacements starting at the same position
        ordered = sorted(
            enumerate(self.edits),
            key=lambda item: (item[1][0], item[1][1] > item[1][0], item[0]),
        )
        out, cursor, dropped = [], 0, 0
        for _, (start, end, text) in ordered:
            if start < cursor:
                # Inside a text already replaced (argument moved by another edit)
                dropped += 1
                continue
            out.append(data[cursor:start])
            out.append(text.encode("utf-8"))
            cursor = end
        out.append(data[cursor:])
        if dropped:
            self.report.add(
                0, "nested", f"{dropped} nested changes: convert the file again"
            )
        return b"".join(out).decode("utf-8")


def convert_source(source, migration_map=None, path="", passes=3, known=None):
    """Convert the source of a Python module.

    Parameters
    ----------
    source : str
        Source of the module (v1)
    migration_map : MigrationMap, optional
        Migration map (default: the one of the package)
    path : str
        Path of the file, for the report
    passes : int
        Maximum number of conversions (nested changes are done by the next one)
    known : dict, optional
        {variable: v2 class}, for the variables of known class

    Returns
    -------
    source : str
        Converted source
    report : Report
        Number of changes and what is left to do
    """
    migration_map = migration_map or MigrationMap()
    newline = "\r\n" if "\r\n" in source else "\n"
    source = source.replace("\r\n", "\n")
    converted, report = _Converter(source, migration_map, path, known).run()
    for _ in range(passes - 1):
        if not any(item["kind"] == "nested" for item in report.todo):
            break
        # The names imported by the first pass are v2 ones: only what depends on the
        # source text is left (container arguments)
        again, second = _Converter(converted, migration_map, path, known).run()
        report.todo = [item for item in report.todo if item["kind"] != "nested"]
        report.todo += [item for item in second.todo if item["kind"] == "nested"]
        report.changes += second.changes
        converted = again
    ast.parse(converted)  # The result is valid
    return converted.replace("\n", newline), report


def convert_notebook(text, migration_map=None, path=""):
    """Convert the code cells of a notebook (IPython magics are kept)."""
    migration_map = migration_map or MigrationMap()
    notebook = json.loads(text)
    total = Report(path)
    # One module for the whole notebook: the names imported by a cell are used by the
    # others
    marker = "# %%pyleecan-cell "
    cells, parts = [], []
    for index, cell in enumerate(notebook.get("cells", [])):
        if cell.get("cell_type") != "code":
            continue
        source = "".join(cell["source"])
        lines = [
            f"pass  #MAGIC#{line}" if line.lstrip().startswith(("%", "!")) else line
            for line in source.split("\n")
        ]
        code = "\n".join(lines)
        try:
            ast.parse(code)
        except SyntaxError:
            total.add(index, "notebook", f"cell {index}: not converted (syntax)")
            continue
        cells.append(index)
        parts.append(f"{marker}{index}\n{code}")
    converted, report = convert_source("\n".join(parts) + "\n", migration_map, path)
    total.changes, total.todo = report.changes, total.todo + report.todo
    head, *pieces = converted.split(marker)
    for piece in pieces:
        number, _, code = piece.partition("\n")
        code = code[:-1] if code.endswith("\n") else code
        code = re.sub(r"pass  #MAGIC#", "", code)
        if head.strip():  # Imports added before the first cell
            code, head = head + code, ""
        cell = notebook["cells"][int(number)]
        cell["source"] = code.splitlines(keepends=True)
    return json.dumps(notebook, indent=1, ensure_ascii=False) + "\n", total


def convert_file(path, migration_map=None, write=False):
    """Convert a .py or .ipynb file.

    Parameters
    ----------
    path : str or Path
        File to convert
    migration_map : MigrationMap, optional
        Migration map (default: the one of the package)
    write : bool
        True to write the file

    Returns
    -------
    text : str
        Converted text
    report : Report
        Number of changes and what is left to do
    """
    path = Path(path)
    text = path.read_bytes().decode("utf-8-sig")
    if path.suffix == ".ipynb":
        converted, report = convert_notebook(text, migration_map, str(path))
    else:
        converted, report = convert_source(text, migration_map, str(path))
    if write and report.changes:
        path.write_bytes(converted.encode("utf-8"))
    return converted, report
