"""Migration map v1 -> v2, read by the migration tool, the AI agents and the errors.

Writes ``pyleecan_migration/migration_map.json``:

- ``imports``: {v1 module: {name: target}}; a target is one of
  - ``{"to": "module:name"}``: the same object elsewhere (v2 path);
  - ``{"method": "Class.method", "static": bool, "self": index, "module": ...}``: the
    function is a method of a class, called on its v1 argument of position
    "self" (interface objects: "module" gives the module of the class);
  - ``{"class_constant": "Class.NAME"}``: the constant is in a class;
  - ``{"removed": reason}``;
- ``modules``: {v1 module: v2 module}, for the modules moved as a whole;
- ``classes``: {v1 class: {"class", "module", "parameters" (positional order of the v1
  constructor: the v2 constructor is keyword-only), "renamed" fields, "removed"
  fields}};
- ``methods``: {class: {method: {"added", "removed", "required"}}}: the parameters
  changed (the methods with the same parameters are not listed);
- ``containers``: what the added container parameters are;
- ``behaviours``: the changes that no table describes (read by people and agents).

Built from the generator tables and from the signatures of the v1 and v2 classes:
to run before the v1 code and the generators are deleted.

    uv run python tools/migration/build_migration_map.py [--check]
"""

import ast
import csv
import importlib
import inspect
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))
MAP_PATH = Path(__file__).parent / "pyleecan_migration" / "migration_map.json"
V1_PATH = MAP_PATH.with_name("v1_classes.json")
NAMES = Path(__file__).with_name("name_map.csv")

PUBLIC = {
    # v2 module -> public module of the users (to confirm: names.md)
    "pyleecan._core.io.load": "pyleecan",
    "pyleecan._core.errors": "pyleecan.errors",
}
"""The users do not import the private package ``_core``"""

CONTAINERS = {
    "lam": "the lamination (or notch) holding the object: lam=machine.stator",
    "lam_label": "optional label of the lamination (its index: Stator-0)",
    "machine": "the machine holding the object",
    "lam_machine": "the machine holding the lamination drawn (an edited copy)",
    "winding": "the winding holding the conductor or the end winding",
    "output": "the Output of the simulation (or holding the sub-output)",
    "simu": "the simulation holding the object",
    "xoutput": "the XOutput of the multi-simulation",
    "loss": "the Loss model holding the loss model",
    "out_loss": "the OutLoss holding the loss result",
    "meshsol": "the MeshSolution holding the mode",
    "solver": "the OptiSolver holding the result",
}

BEHAVIOURS = [
    "No parent links: obj.parent does not exist. A method that read its container "
    "takes it as an argument (see methods and containers).",
    "Constructors are keyword-only, without init_dict= and init_str=: use "
    "Class.from_dict(data) or Class(**fields).",
    "Values are validated on creation and assignment (errors of pyleecan.errors: "
    "CheckTypeError, CheckMinError, CheckMaxError); an int given to a float field "
    "is stored as a float; unknown attributes are refused.",
    "An assigned list or dict is copied by the validation: read it back from the "
    "object before changing it.",
    "Without its machine, a lamination label has no index (Stator, not Stator-0).",
    "The logger of a simulation is found by the simulation in progress, not by the "
    "parents: get_logger(obj) instead of obj.get_logger().",
    "FEMM functions are methods of femm_pyleecan (one object per FEMM instance, "
    "FEMM commands with femm.handler.mi_...); gmsh and PyVista functions are static "
    "methods of gmsh_pyleecan and pv_plotter_pyleecan.",
    "Pickle files (.pkl) do not load: save them as .json with v1 before upgrading. "
    ".h5 files are converted by tools/migration.",
    "Functions given by their source (lambda or .py file of ParamExplorer, "
    "DataKeeper, PostFunction) may hold v1 imports: convert them too.",
    "SciDataTool is the sub-package pyleecan.scidatatool.",
]


def load_names():
    """v1 and current path -> v2 module (from name_map.csv)."""
    final = {}
    with open(NAMES, encoding="utf-8") as file:
        for row in csv.DictReader(file):
            for path in [*row["legacy"].split(" + "), row["current"]]:
                if path.endswith(".py") and row["final"].endswith(".py"):
                    final.setdefault(path, module_name(row["final"]))
    return final


def module_name(path):
    parts = list(Path(path).with_suffix("").parts)
    if parts[0] == "src":
        parts = parts[1:]
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(parts)


def public_names(path):
    """Functions, classes and constants defined by a module (not imported)."""
    names = {}
    for node in ast.parse(path.read_text(encoding="utf-8-sig")).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names[node.name] = type(node).__name__
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    names[target.id] = "Assign"
        elif isinstance(node, ast.Try):  # Definitions guarded by an import
            for item in node.body:
                if isinstance(item, (ast.FunctionDef, ast.ClassDef)):
                    names[item.name] = type(item).__name__
    return {name: kind for name, kind in names.items() if name != "__all__"}


def argument_index(path, function, parameter):
    """Position of a parameter of a v1 function (0 without parameter name)."""
    if not parameter:
        return 0
    for node in ast.parse(path.read_text(encoding="utf-8-sig")).body:
        if isinstance(node, ast.FunctionDef) and node.name == function:
            names = [argument.arg for argument in node.args.args]
            return names.index(parameter) if parameter in names else None
    return None


def target(module, name):
    return {"to": f"{PUBLIC.get(module, module)}:{name}"}


# ---------------------------------------------------------------------------


def build_classes():
    from pyleecan.Classes_pydantic._class_info import ClassInfo
    from pyleecan.Classes_pydantic._import import import_class
    from pyleecan.classes_common.class_lookup import NORMALIZATION_CLASS_NAMES
    from pyleecan.definitions import DOC_DIR
    from pyleecan.Generator.read_fct import read_all

    info = ClassInfo().get_dict()
    classes, methods = {}, {}
    legacy_classes = {}
    for old in sorted(read_all(DOC_DIR)):
        new = NORMALIZATION_CLASS_NAMES.get(old, old)
        module = info[new]["module"].split(".")
        module = ".".join(["pyleecan", *module[2:]])
        legacy = getattr(importlib.import_module(f"pyleecan.Classes.{old}"), old)
        cls = import_class(new)
        parameters = [
            name
            for name in inspect.signature(legacy.__init__).parameters
            if name not in ("self", "init_dict", "init_str", "args", "kwargs")
        ]
        fields = set(cls.model_fields)
        aliases = {
            field.alias: name for name, field in cls.model_fields.items() if field.alias
        }
        classes[old] = {
            "class": new,
            "module": module,
            "package": module.rpartition(".")[0],
            "mothers": [
                base.__name__
                for base in cls.__mro__[1:]
                if base.__module__.startswith("pyleecan.Classes_pydantic.")
                and not base.__module__.split(".")[2].startswith("_")
            ],
            "parameters": parameters,
            "renamed": {p: aliases[p] for p in parameters if p in aliases},
            "removed": [p for p in parameters if p not in fields and p not in aliases],
        }
        legacy_classes[new] = (legacy, cls)
    for new, (legacy, cls) in sorted(legacy_classes.items()):
        changes = {}
        for name in sorted(vars(legacy)):
            change = method_change(vars(legacy)[name], cls, name)
            if change:
                changes[name] = change
        if changes:
            methods[new] = changes
    return classes, methods


IGNORED_METHODS = {
    "as_dict",
    "compare",
    "copy",
    "_set_None",
    "from_dict",
    "save",
    "get_logger",
    "__init__",
    "__str__",
    "__eq__",
    "__sizeof__",
}


def method_change(legacy, cls, name):
    """Parameters changed between a v1 method and the v2 one, None if same."""
    if isinstance(legacy, staticmethod):
        legacy = legacy.__func__
    if isinstance(inspect.getattr_static(cls, name, None), classmethod):
        return None  # Support of the classes (pydantic), same name by chance
    if not inspect.isfunction(legacy) or name in IGNORED_METHODS:
        return None
    if name.startswith(("_get_", "_set_")) and not hasattr(cls, name):
        return None  # Legacy property accessors
    current = inspect.getattr_static(cls, name, None)
    if isinstance(current, (staticmethod, classmethod)):
        current = current.__func__
    if not inspect.isfunction(current):
        return {"removed_method": True}
    old = inspect.signature(legacy).parameters
    new = {
        key: parameter
        for key, parameter in inspect.signature(current).parameters.items()
        # Constants of the method modules, given by the generator as keyword-only
        # defaults: internal
        if key in CONTAINERS
        or key in old
        or parameter.kind is not parameter.KEYWORD_ONLY
    }
    added = [p for p in new if p not in old]
    removed = [p for p in old if p not in new]
    required = [
        p
        for p in new
        if p in old
        and new[p].default is inspect.Parameter.empty
        and old[p].default is not inspect.Parameter.empty
    ]
    kept = [p for p in old if p in new]
    reordered = [p for p in new if p in old] != kept
    change = {}
    if added:
        change["added"] = added
    if removed:
        change["removed"] = removed
    if required:
        change["required"] = required
    if reordered:
        change["reordered"] = list(new)
    # A parameter added before a v1 one shifts the positional arguments
    positions = {p: i for i, p in enumerate(new)}
    if any(positions[a] < positions[k] for a in added for k in kept if k in positions):
        change["position_shift"] = list(new)
    return change or None


def build_imports(final, classes):
    from pyleecan.classes_common import errors as shared_errors
    from pyleecan.Generator.ClassGenerator.New.femm_object import INTERFACE_OBJECTS
    from pyleecan.Generator.ClassGenerator.New.generate_function_new_classes import (
        FUNCTION_ERRORS,
        SKIPPED_FUNCTION_MODULES,
    )
    from pyleecan.Generator.ClassGenerator.New.moved_functions import (
        DEPRECATED_MODULES,
        MERGED_MODULES,
        MOVED_FUNCTIONS,
        REMOVED_FUNCTION_ALIASES,
    )

    imports, problems = {}, []
    shared = {
        name for name, value in vars(shared_errors).items() if isinstance(value, type)
    }
    errors_module = "pyleecan._core.errors"

    # Classes: pyleecan.Classes.X and the external SciDataTool
    for old, spec in classes.items():
        imports[f"pyleecan.Classes.{old}"] = {
            old: target(spec["package"], spec["class"])
        }
        if spec["package"] == "pyleecan.scidatatool":
            imports.setdefault("SciDataTool", {})[old] = target(
                spec["package"], spec["class"]
            )
            imports[f"SciDataTool.Classes.{old}"] = {
                old: target(spec["package"], spec["class"])
            }
    imports["pyleecan.Classes.import_all"] = {
        "*": {"removed": "import each class from its package"}
    }
    imports["pyleecan.Classes._frozen"] = {
        "FrozenClass": {"removed": "base of the v1 classes: use PyleecanModel"},
        "FrozenError": {"removed": "an unknown attribute raises AttributeError"},
    }
    imports["pyleecan.Classes._check"] = {
        name: target(errors_module, name)
        if name in shared
        else {"removed": "done by the validation of the classes"}
        for name in public_names(SRC / "pyleecan/Classes/_check.py")
        if not name.startswith("_")
    }
    imports["pyleecan.Classes._FEMMHandler"] = {
        "_FEMMHandler": target("pyleecan.interfaces.femm.femm_handler", "_FEMMHandler")
    }

    raised = {  # Errors raised by the v1 code
        node.exc.func.id
        for folder in ("Methods", "Functions")
        for path in (SRC / "pyleecan" / folder).rglob("*.py")
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8-sig")))
        if isinstance(node, ast.Raise)
        and isinstance(node.exc, ast.Call)
        and isinstance(node.exc.func, ast.Name)
    }
    # Method modules: the errors and the constants (a method is called on its class)
    from pyleecan.Classes_pydantic._import import LOOKUP

    for path in sorted((SRC / "pyleecan/Methods").rglob("*.py")):
        module = module_name(path.relative_to(ROOT).as_posix())
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for node in tree.body:  # Errors imported from another methods package
            if isinstance(node, ast.ImportFrom):
                for alias in node.names:
                    if alias.name in shared and "Error" in alias.name:
                        imports.setdefault(module, {})[alias.asname or alias.name] = (
                            target(errors_module, alias.name)
                        )
        for name, kind in public_names(path).items():
            if kind == "Assign" and not name.startswith("_"):
                owner = next(
                    (
                        cls
                        for cls in map(
                            LOOKUP.find_class, reversed(module.split(".")[2:])
                        )
                        if cls
                    ),
                    None,
                )
                current = owner and Path(inspect.getfile(owner))
                if owner is not None and name in public_names(current):
                    module_path = classes[
                        next(
                            k
                            for k, v in classes.items()
                            if v["class"] == owner.__name__
                        )
                    ]["module"]
                    spec = target(module_path, name)
                elif f"{module}.{name}" in REPLACED_CONSTANTS:
                    spec = {"removed": REPLACED_CONSTANTS[f"{module}.{name}"]}
                elif owner is not None and hasattr(owner, name):
                    spec = {"class_constant": f"{owner.__name__}.{name}"}
                else:
                    spec = {"removed": "constant of the v1 methods"}
                    for assign in tree.body:
                        if isinstance(assign, ast.Assign) and name in {
                            getattr(item, "id", "") for item in assign.targets
                        }:
                            if isinstance(assign.value, ast.Constant):
                                spec["value"] = ast.unparse(assign.value)
                imports.setdefault(module, {})[name] = spec
            if kind == "ClassDef":
                new = "PyleecanImportError" if name == "ImportError" else name
                if new in shared:
                    imports.setdefault(module, {})[name] = target(errors_module, new)
                elif name in REPLACED_ERRORS:
                    imports.setdefault(module, {})[name] = {
                        "removed": REPLACED_ERRORS[name]
                    }
                elif name in raised:
                    problems.append(f"error without target: {module}.{name}")
                elif name not in ("File", "Variable", "MATC"):
                    imports.setdefault(module, {})[name] = {
                        "removed": "never raised in v1"
                    }

    # Functions
    merged = {}  # legacy module -> [(new module, renames, dropped)]
    for new, spec in MERGED_MODULES.items():
        for legacy, renames in spec["sources"]:
            merged[legacy] = (new, renames, spec["dropped"])
    interface = {}
    for spec in INTERFACE_OBJECTS:
        interface[spec.package] = spec
    skipped = {
        str(p.with_suffix("").as_posix()).replace("/", "."): reason
        for p, reason in SKIPPED_FUNCTION_MODULES.items()
    }
    root = SRC / "pyleecan/Functions"
    for path in sorted(root.rglob("*.py")):
        relative = path.relative_to(root)
        if relative.parts[0] in ("_smoot", "_swat_em"):
            continue
        legacy = ".".join(relative.with_suffix("").parts)
        if legacy.endswith("__init__"):
            legacy = legacy[: -len(".__init__")] if "." in legacy else ""
        module = "pyleecan.Functions" + ("." + legacy if legacy else "")
        names = public_names(path)
        moved = MOVED_FUNCTIONS.get(legacy, ())
        moved = {
            s.legacy_name: s for s in ((moved,) if hasattr(moved, "method") else moved)
        }
        errors = FUNCTION_ERRORS.get(legacy, {})
        folder = legacy.rpartition(".")[0]
        final_module = final.get(path.relative_to(ROOT).as_posix())
        entry = {}
        for name, kind in names.items():
            if name.startswith("_") and name not in moved:
                continue
            if name in errors or (kind == "ClassDef" and name in shared):
                entry[name] = target(errors_module, errors.get(name, name))
            elif name in moved:
                spec = moved[name]
                if spec.bound:  # The static version has the v1 signature
                    entry[name] = {
                        "method": f"{spec.class_name}._{spec.method}",
                        "static": True,
                        "note": f"or {spec.class_name}.{spec.method}, on the object",
                    }
                else:
                    entry[name] = {
                        "method": f"{spec.class_name}.{spec.method}",
                        "static": spec.static,
                    }
                    if not spec.static:
                        entry[name]["self"] = argument_index(
                            path, name, spec.self_parameter
                        )
            elif f"{legacy}.{name}" in MOVED_HELPERS:
                method, static = MOVED_HELPERS[f"{legacy}.{name}"]
                entry[name] = {"method": method, "static": static}
            elif moved and kind == "Assign":
                entry[name] = {
                    "removed": "read it from pyleecan.definitions.config_dict"
                    '["PLOT"]["COLOR_DICT"] or from the class constants'
                }
            elif legacy in DEPRECATED_MODULES:
                entry[name] = {"removed": DEPRECATED_MODULES[legacy]}
            elif legacy in skipped:
                entry[name] = {"removed": skipped[legacy]}
            elif legacy in merged:
                new, renames, dropped = merged[legacy]
                if name in dropped:
                    entry[name] = {"removed": "check dropped"}
                else:
                    current = (
                        SRC
                        / "pyleecan/Functions_pydantic"
                        / (new.replace(".", "/") + ".py")
                    )
                    entry[name] = target(
                        final[current.relative_to(ROOT).as_posix()],
                        renames.get(name, name),
                    )
            elif folder in interface and kind == "FunctionDef":
                spec = interface[folder]
                current = f"src/pyleecan/Functions_pydantic/{folder.replace('.', '/')}/{spec.module}.py"
                entry[name] = {
                    "method": f"{spec.class_name}.{name}",
                    "static": spec.handler is None,
                    "module": final[current],
                }
                index = (
                    argument_index(path, name, spec.handler) if spec.handler else None
                )
                if index is not None:
                    entry[name].update(static=False, self=index)
                else:
                    entry[name]["static"] = True
            elif final_module and not final_module.startswith("tools."):
                entry[name] = target(final_module, name)
            elif final_module:
                entry[name] = {"removed": "in tools/migration (one file format in v2)"}
            else:
                entry[name] = {"removed": REMOVED_REASONS.get(legacy, "")}
                if not REMOVED_REASONS.get(legacy):
                    problems.append(f"function without target: {module}.{name}")
        if entry:
            imports[module] = entry
    imports["pyleecan.Functions.MeshSolution.build_meshsolution"] = {
        name: {
            "removed": "use MeshSolution(label=, mesh=, solution_dict=, dimension=, group=)"
        }
        for name in ("build_meshsolution",)
    }
    assert "MeshSolution.build_meshsolution" in REMOVED_FUNCTION_ALIASES
    # SciDataTool as an external package
    for module in [
        m for m in imports if m.startswith("pyleecan.Functions.SciDataTool")
    ]:
        external = module.replace(
            "pyleecan.Functions.SciDataTool", "SciDataTool.Functions"
        )
        imports[external] = imports[module]
    return imports, problems


REPLACED_ERRORS = {"ElmerProcessError": "RuntimeError"}
"""Errors replaced by a standard one"""

REPLACED_CONSTANTS = {
    "pyleecan.Methods.Simulation.MagElmer.MagElmer_BP_dict": "use MagElmer._get_BP_dict()",
    "pyleecan.Methods.Simulation.StructElmer.StructElmer_BP_dict": (
        "use StructElmer._get_BP_dict()"
    ),
}
"""Constants replaced by a method"""

MOVED_HELPERS = {
    "Optimization.tournamentDCD.choseDCD": ("OptiGenAlgNsga2Deap.choseDCD", True),
}
"""Helpers moved with a function"""

REMOVED_REASONS = {
    "check_parent": "no parent links: the container is an argument",
    "get_logger": "use pyleecan._core.logger_context.get_logger",
    "Load.import_class": "import the class from its package",
    "Load.load_pkl": "pickle files are not read in v2",
    "Save.save_pkl": "pickle files are not written in v2",
    "Save.save_hdf5": ".h5 files are not written in v2",
    "copy": "use obj.model_copy(deep=True)",
    "Converter.Utils.EquivalentError": "unused error",
    "Converter.Utils.ConvertionError": "see pyleecan.errors",
}


def build_modules(final):
    """Modules moved as a whole (GUI, root of the package)."""
    modules = {}
    for path, module in sorted(final.items()):
        if path.startswith("src/pyleecan/GUI/") or (
            path.startswith("src/pyleecan/") and path.count("/") == 2
        ):
            old = module_name(path)
            if old != module:
                modules[old] = module
    return modules


def verify(data, final):
    """Targets that do not exist in the current code (empty when correct)."""
    current = {}  # v2 module -> path of the current module
    with open(NAMES, encoding="utf-8") as file:
        for row in csv.DictReader(file):
            if row["current"].endswith(".py") and row["final"].endswith(".py"):
                if row["action"] not in ("inline", "absorb"):
                    current[module_name(row["final"])] = ROOT / row["current"]
    from pyleecan.Classes_pydantic._import import import_class

    back = {value: key for key, value in PUBLIC.items()}
    errors, cache = [], {}
    for module, names in data["imports"].items():
        for name, spec in names.items():
            if "to" in spec:
                new_module, _, new = spec["to"].partition(":")
                if new_module.count(".") == 1 and new in {
                    c["class"] for c in data["classes"].values()
                }:
                    continue
                path = current.get(back.get(new_module, new_module))
                if path is None:
                    errors.append(f"{module}.{name}: no module {new_module}")
                    continue
                if path not in cache:
                    cache[path] = public_names(path)
                if new not in cache[path]:
                    errors.append(
                        f"{module}.{name}: {new} not in {path.relative_to(ROOT)}"
                    )
            elif "method" in spec:
                owner, _, method = spec["method"].partition(".")
                if "module" in spec:
                    path = current[spec["module"]]
                    tree = ast.parse(path.read_text(encoding="utf-8"))
                    found = any(
                        isinstance(node, ast.FunctionDef) and node.name == method
                        for cls in tree.body
                        if isinstance(cls, ast.ClassDef)
                        for node in cls.body
                    )
                else:
                    found = hasattr(import_class(owner), method)
                if not found:
                    errors.append(f"{module}.{name}: no method {spec['method']}")
    return errors


def build():
    final = load_names()
    classes, methods = build_classes()
    imports, problems = build_imports(final, classes)
    data = {
        "imports": dict(sorted(imports.items())),
        "modules": build_modules(final),
        "classes": classes,
        "methods": methods,
        "containers": CONTAINERS,
        "behaviours": BEHAVIOURS,
    }
    return data, problems + verify(data, final)


def build_v1_classes():
    """Reference of the v1 classes, to find what a user changed in them."""
    from pyleecan_migration.classes import digest, read_class

    from pyleecan import __version__

    classes = {"VERSION": __version__}
    package = ROOT / "src" / "pyleecan"
    for path in sorted((package / "Generator" / "ClassesRef").rglob("*.csv")):
        legacy = read_class(path)
        folder = package.joinpath("Methods", *legacy.package.split("."), legacy.name)
        classes[legacy.name] = {
            "properties": {
                p["name"]: [p[key] for key in ("type", "value", "min", "max")]
                for p in legacy.properties
            },
            "methods": {
                method: digest(folder.joinpath(*method.split(".")).with_suffix(".py"))
                for method in legacy.methods
            },
            "constants": {
                key: value
                for key, value in legacy.constants.items()
                if key != "VERSION"
            },
        }
    return classes


def render_v1(classes):
    """One line per class."""
    lines = [f"{json.dumps(k)}: {json.dumps(v)}" for k, v in classes.items()]
    return "{\n" + ",\n".join(lines) + "\n}\n"


def render(data):
    return json.dumps(data, indent=1, sort_keys=False) + "\n"


def main():
    data, problems = build()
    for problem in problems:
        print(problem)
    print(
        {
            "imported names": sum(len(v) for v in data["imports"].values()),
            "modules": len(data["modules"]),
            "classes": len(data["classes"]),
            "methods changed": sum(len(v) for v in data["methods"].values()),
            "problems": len(problems),
        }
    )
    if "--check" in sys.argv:
        if MAP_PATH.read_text(encoding="utf-8") != render(data):
            print("migration_map.json is not up to date")
            return 1
    else:
        MAP_PATH.write_text(render(data), encoding="utf-8", newline="")
        V1_PATH.write_text(render_v1(build_v1_classes()), encoding="utf-8", newline="")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
