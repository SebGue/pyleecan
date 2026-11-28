"""Type hints drafted from the numpydoc docstrings (PLAN.md Step 5).

A modernization pass of the method generator: the parameters and the return
of a function get the annotation of their documented type, when this type is
recognized (TYPE_NAMES, Pyleecan classes); the other documented types are
reported for review (``unrecognized``). The classes named in the hints are
imported under ``if TYPE_CHECKING:`` (no runtime import, so no import cycle;
Python 3.14 evaluates the annotations lazily).

The pass is idempotent: annotated parameters and returns are kept.
"""

import ast
import io
import re
import tokenize
from importlib.util import resolve_name

from pyleecan.classes_common.class_lookup import (
    NORMALIZATION_CLASS_NAMES,
    class_module_name,
)

BUILTIN_TYPES = {
    "bool": "bool",
    "boolean": "bool",
    "int": "int",
    "float": "float",
    "complex": "complex",
    "str": "str",
    "string": "str",
    "dict": "dict",
    "list": "list",
    "tuple": "tuple",
    "slice": "slice",
    "none": "None",  # Alternative of a return override (np.ndarray | None)
}
"""Documented builtin types (lowercase) -> annotation"""

IMPORTED_TYPES = {
    "ndarray": ("np.ndarray", ("numpy", "np")),
    "array": ("np.ndarray", ("numpy", "np")),
    "numpy.ndarray": ("np.ndarray", ("numpy", "np")),
    "np.ndarray": ("np.ndarray", ("numpy", "np")),
    "numpy array": ("np.ndarray", ("numpy", "np")),
    "matplotlib.figure.figure": ("Figure", ("matplotlib.figure", "Figure")),
    "matplotlib.axes.axes": ("Axes", ("matplotlib.axes", "Axes")),
    # The femm parameters hold the FEMM interface object (femm_object.py), its
    # handler is femm.handler
    "femmhandler": (
        "femm_pyleecan",
        ("pyleecan.Functions_new.FEMM.femm_pyleecan", "femm_pyleecan"),
    ),
    "matplotlib.patches.polygon": ("Polygon", ("matplotlib.patches", "Polygon")),
    "matplotlib.patches.circle": ("Circle", ("matplotlib.patches", "Circle")),
    "logger": ("Logger", ("logging", "Logger")),
    "callable": ("Callable", ("collections.abc", "Callable")),
    "any": ("Any", ("typing", "Any")),
    "function": ("Callable", ("collections.abc", "Callable")),
}
"""Documented types needing an import -> (annotation, (module, name)); a
("numpy", "np") import is ``import numpy as np``"""

NONE_SUFFIXES = (" or none", ", optional", " (optional)", " or None")

_SCHEMATICS_RETURNS = (
    ("matplotlib.figure.Figure", "matplotlib.axes.Axes"),
    ("Lamination",),
)
RETURN_OVERRIDES = {
    # is_return_default=True returns the default lamination of the schematics
    ("slot", name): _SCHEMATICS_RETURNS
    for name in (
        "plot_schematics",
        "plot_schematics_constant_tooth",
        "plot_schematics_radial",
        "plot_schematics_top_flat",
    )
}
"""(sub-package, function) or (sub-package, class, function), the class key
first -> returns whose docstring is incomplete: the
alternatives of the union, each a tuple of documented types (a tuple hint
when there are several)"""

# B(H) models: H is a value or an array of values, B follows H
_BH_FUNC_PARAMETERS = {
    "H": ("float", "ndarray"),
    "Bs": ("float",),
    "a": ("float",),
    "mu_a": ("float",),
}
RETURN_OVERRIDES[("material", "BH_func")] = (("float",), ("ndarray",))
# Lamination plots: the figure, or the patches (is_display=False); the docstring
# lists both without "or"
for _class in ("LamSlotWind", "LamSlotMultiWind", "LamSlotMulti"):
    RETURN_OVERRIDES[("machine", _class, "plot")] = (
        ("list",),
        ("matplotlib.figure.Figure", "matplotlib.axes.Axes"),
    )
# Periodicity: None when the periodicity cannot be found
for _key in (
    ("machine", "comp_periodicity_geo"),
    ("machine", "comp_periodicity_spatial"),
    ("machine", "WindingSC", "comp_periodicity"),
):
    RETURN_OVERRIDES[_key] = (("int or None", "bool"),)
# get_BH returns None when the B(H) curve is not defined (checked by MatMagnetics)
RETURN_OVERRIDES[("material", "get_BH")] = (("ndarray",), ("None",))
# plot_BH documents "None" but returns the figure
RETURN_OVERRIDES[("material", "plot_BH")] = (("matplotlib.figure.Figure",),)
# Step 8: functions moved to the classes, undocumented returns
RETURN_OVERRIDES[("mesh", "get_area")] = (("float",),)
RETURN_OVERRIDES[("mesh", "get_indices_limited")] = (("ndarray",), ("list",))
RETURN_OVERRIDES[("simulation", "run_multisim_step")] = (("Output",),)
# Step 8: interface objects, undocumented returns
RETURN_OVERRIDES[("FEMM", "comp_FEMM_Jcus")] = (("float",),)
RETURN_OVERRIDES[("FEMM", "comp_FEMM_torque")] = (("float",),)
RETURN_OVERRIDES[("FEMM", "create_FEMM_bar")] = (("str", "list"),)
RETURN_OVERRIDES[("FEMM", "create_FEMM_circuit_material")] = (("str", "list", "list"),)
RETURN_OVERRIDES[("FEMM", "create_FEMM_magnet")] = (("str", "list"),)
RETURN_OVERRIDES[("FEMM", "create_FEMM_materials")] = (("dict", "dict"),)
RETURN_OVERRIDES[("FEMM", "_get_radius_boundary")] = (("float", "float"),)
RETURN_OVERRIDES[("GMSH", "_add_agline_to_dict")] = (("None",),)
# Step 15: wrong documented returns of the gmsh helpers (a list of line tags
# documented "int", None when the point is new, the three point tags of a
# line documented "float")
RETURN_OVERRIDES[("GMSH", "_find_lines_from_point")] = (("list",),)
RETURN_OVERRIDES[("GMSH", "_find_point_tag")] = (("int or None", "float", "float"),)
RETURN_OVERRIDES[("GMSH", "_find_points_from_line")] = (("list",),)
# Step 15: utilities whose number of returned values depends on their flags
# (return_indices, return_inverse...): Any until they get overloads
for _key in (
    ("SciDataTool", "union1d_tol"),
    ("SciDataTool", "unique_tol"),
    ("Save", "split_obj_dict"),  # recursive on any value
):
    RETURN_OVERRIDES[_key] = (("any",),)
# Step 15: documented returns missing values
RETURN_OVERRIDES[("SciDataTool", "integrate_local_pattern")] = (("ndarray", "ndarray"),)
# Step 15: None when the file has no shape header (load_array)
RETURN_OVERRIDES[("Load", "load_array")] = (("ndarray",), ("None",))
RETURN_OVERRIDES[("SciDataTool", "filter_spectral_leakage")] = (
    ("ndarray", "ndarray", "ndarray", "ndarray"),
)
# find_wind_phase_color documents the color only: it returns (color, sign), the
# color being "w" or an RGBA list of PHASE_COLORS
RETURN_OVERRIDES[("machine", "find_wind_phase_color")] = (
    ("str or list", "str or None"),
)

SPECIAL_METHOD_RETURNS = {
    "__len__": "int",
    "__bool__": "bool",
    "__str__": "str",
    "__repr__": "str",
}
"""Return type of the special methods (Python data model), when undocumented"""

CONVENTIONAL_PARAMETERS = {
    "fig": ("matplotlib.figure.Figure",),
    "ax": ("matplotlib.axes.Axes",),
    "edgecolor": ("str",),
    "save_path": ("str",),
    "win_title": ("str",),
    "is_show_fig": ("bool",),
}
"""Parameters with the same meaning everywhere (plot functions): their type
when the docstring does not document them"""

PARAMETER_OVERRIDES = {
    ("material", "BH_func"): _BH_FUNC_PARAMETERS,
    ("simulation", "init_logger"): {"output": ("XOutput",)},  # "XOuput" (typo)
    ("output", "set_default_simulation"): {"OP_matrix": ("OPMatrix", "ndarray")},
    ("material", "plot_BH"): {
        "fig": ("matplotlib.figure.Figure",),
        "grid": ("bool",),
        "color": ("str",),
        "is_show_fig": ("bool",),
    },
    # None on purpose (plots without winding matrix: first phase color)
    ("machine", "find_wind_phase_color"): {"wind_mat": ("ndarray", "None")},
    # Step 8: functions moved to the classes, parameters missing in their
    # docstrings
    ("scidatatool", "animate_as_gif"): {"func": ("callable",)},
    **{
        ("mesh", name): {
            "name": ("str",),
            "symbol": ("str",),
            "unit": ("str",),
            "type_element": ("str",),
        }
        for name in ("build_solution_data", "build_solution_vector")
    },
    # DEAP individuals (lists of design variable values with attributes added
    # by DEAP: fitness, output...): not typed
    **{
        ("optimization", name): {"indiv": ("any",)}
        for name in ("check_cstr", "evaluate", "update")
    },
    ("output", "comp_MTPA"): {
        "machine": ("Machine",),
        "N0_min": ("float",),
        "N0_max": ("float",),
        "Nspeed": ("int",),
        "Ntorque": ("int",),
    },
    ("simulation", "log_datakeeper_step_result"): {
        "simulation": ("Simulation",),
        "datakeeper_list": ("list",),
        "index": ("int", "None"),
        "simu_type": ("str",),
    },
    ("simulation", "run_multisim_step"): {"datakeeper_list": ("list",)},
    # Step 8: interface objects (femm_pyleecan, gmsh_pyleecan,
    # pv_plotter_pyleecan), parameters missing in the docstrings; objects of
    # the external APIs (gmsh model, PyVista plotters and meshes) not typed
    ("FEMM", "comp_FEMM_Jcus"): {
        "lam": ("LamSlotWind",),
        "cname": ("str",),
        "I": ("ndarray",),
        "j_t0": ("int",),
        "is_mmf": ("bool",),
    },
    ("FEMM", "comp_FEMM_torque"): {"rotor_groups": ("list",), "sym": ("int",)},
    ("FEMM", "create_FEMM_boundary_conditions"): {
        "line_label": ("str",),
        "BC_dict": ("dict",),
    },
    ("FEMM", "create_FEMM_circuit_material"): {
        "is_eddies": ("bool",),
        "is_mmf": ("bool",),
        "j_t0": ("int",),
        "materials": ("list",),
    },
    ("FEMM", "create_FEMM_magnet"): {"is_mmf": ("bool",)},
    ("FEMM", "create_FEMM_materials"): {"j_t0": ("int",)},
    ("FEMM", "draw_FEMM"): {"type_BH_rotor": ("int",)},
    ("FEMM", "draw_FEMM_surfaces"): {"type_set_BC": ("int",)},
    ("FEMM", "get_airgap_surface"): {
        "lam_int": ("Lamination",),
        "lam_ext": ("Lamination",),
        "sym": ("int",),
    },
    ("FEMM", "get_sliding_band"): {"lam_int": ("Lamination",), "lam_ext": ("Lamination",)},
    ("FEMM", "_get_radius_boundary"): {"sym": ("int",)},
    ("GMSH", "comp_gmsh_mesh_dict"): {"surface": ("Surface",), "user_mesh_dict": ("dict",)},
    ("GMSH", "draw_surf_line"): {"model": ("any",)},
    ("GMSH", "_add_agline_to_dict"): {"gmodel": ("any",), "line": ("Line",), "d": ("dict",)},
    **{
        ("GMSH", name): {"d": ("dict",)}
        for name in ("_find_lines_from_point", "_find_point_tag", "_find_points_from_line")
    },
    ("GMSH", "get_boundary_condition"): {"line": ("Line",), "boundary_prop": ("dict",)},
    # Step 15: wrong documented types
    ("GMSH", "get_air_box"): {"machine": ("Machine",)},  # "float"
    ("SciDataTool", "change_referential_waveform"): {"angle0": ("ndarray",)},  # "float"
    ("SciDataTool", "read_input_strings"): {"axis_data": ("dict",)},  # "ndarray": {axis name: values}
    ("SciDataTool", "plot_2D"): {"Xdatas": ("ndarray", "list")},  # list of ndarray too
    ("Electrical", "comp_loss_joule"): {"OP": ("OPdq",)},  # "OP": reads Id_ref, Iq_ref
    ("Save", "save_json"): {"class_to_split": ("tuple",)},  # "list", tuple default
    ("Save", "split_obj_dict"): {"obj_dict": ("any",)},  # recursive on any value
    ("Plot", "plot_glyph_pv"): {"pv_plotter": ("any",)},
    ("Plot", "plot_mesh_field"): {
        "pv_plotter": ("any",),
        "sargs": ("dict",),
        "field_name": ("str",),
        "clim": ("list", "None"),
        "mesh_pv": ("any",),
        "field": ("ndarray",),
        "phase": ("complex",),
        "colormap": ("str",),
    },
    ("Plot", "plot_surf_deflection"): {
        "pv_plotter": ("any",),
        "sargs": ("dict",),
        "surf_pv": ("any",),
        "vect_field": ("ndarray",),
    },
}
"""(sub-package, function) -> {parameter: documented types (alternatives of
the union)} for the parameters missing in the docstring (legacy Methods are
not modified)"""


def add_type_hints(source, package, gen_dict, class_name=None, unrecognized=None):
    """Annotate the functions of a module from their numpydoc docstrings.

    Parameters
    ----------
    source : str
        Source of the module
    package : str
        Package of the module (to write the relative class imports)
    gen_dict : dict
        Generation dictionary (contains all the csv data)
    class_name : str, optional
        Class of the methods (its name documents the self parameter only)
    unrecognized : collections.Counter, optional
        Updated with the documented types that are not recognized

    Returns
    -------
    source : str
        Annotated source
    """
    tree = ast.parse(source)
    subpackage = package.split(".")[2] if package.count(".") >= 2 else None
    class_names = {NORMALIZATION_CLASS_NAMES.get(name, name): name for name in gen_dict}
    edits = []  # (start, end, text) in characters of a line, by line
    imports = {}  # name -> (module, name)
    string_annotations = False  # Classes of string annotations to import
    # The functions of the module and the methods of its classes (the
    # interface objects of the functions: femm_pyleecan...)
    functions = list(tree.body) + [
        item
        for node in tree.body
        if isinstance(node, ast.ClassDef)
        for item in node.body
    ]
    for node in functions:
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        docstring = ast.get_docstring(node) or ""
        documented = _section_types(docstring, "Parameters")
        overridden = PARAMETER_OVERRIDES.get((subpackage, node.name), {})
        arguments = node.args.posonlyargs + node.args.args + node.args.kwonlyargs
        defaults = dict(
            zip(
                [arg.arg for arg in node.args.posonlyargs + node.args.args][
                    len(node.args.posonlyargs + node.args.args)
                    - len(node.args.defaults) :
                ],
                node.args.defaults,
            )
        )
        defaults.update(
            {
                arg.arg: default
                for arg, default in zip(node.args.kwonlyargs, node.args.kw_defaults)
                if default is not None
            }
        )
        # Classes named by the existing (legacy) string annotations
        # (``other: "MeshMat"``): imported for type checking too
        for annotation in [arg.annotation for arg in arguments] + [node.returns]:
            if (
                isinstance(annotation, ast.Constant)
                and isinstance(annotation.value, str)
                and annotation.value in class_names
            ):
                imports[annotation.value] = ("class", class_names[annotation.value])
                string_annotations = True
        for arg in arguments:
            if arg.annotation is not None or arg.arg in ("self", "cls"):
                continue
            default = defaults.get(arg.arg)
            is_none = isinstance(default, ast.Constant) and default.value is None
            if arg.arg in overridden:
                hint = _union_hint(overridden[arg.arg], class_names, imports)
            elif arg.arg not in documented:
                # Undocumented: conventional name, or a bool default (flag)
                if arg.arg in CONVENTIONAL_PARAMETERS:
                    hint = _union_hint(
                        CONVENTIONAL_PARAMETERS[arg.arg], class_names, imports
                    )
                elif isinstance(default, ast.Constant) and isinstance(
                    default.value, bool
                ):
                    hint = "bool"
                else:
                    continue
            else:
                hint = _annotation(
                    documented[arg.arg], class_names, imports, unrecognized
                )
            if hint is None:
                continue
            if not _default_matches(hint, default):
                if unrecognized is not None:  # The docstring contradicts the code
                    unrecognized[
                        f"{documented[arg.arg]} (default {ast.unparse(default)})"
                    ] += 1
                continue
            if is_none and not hint.endswith("| None"):
                hint += " | None"
            line_text = source.splitlines()[arg.end_lineno - 1]
            if line_text[arg.end_col_offset : arg.end_col_offset + 1] == "=":
                # PEP 8: spaces around the "=" of an annotated parameter
                edits.append((arg.end_lineno, arg.end_col_offset + 1, " "))
                edits.append((arg.end_lineno, arg.end_col_offset, f": {hint} "))
            else:
                edits.append((arg.end_lineno, arg.end_col_offset, ": " + hint))
        if node.returns is None:
            override = RETURN_OVERRIDES.get(
                (subpackage, class_name, node.name),
                RETURN_OVERRIDES.get((subpackage, node.name)),
            )
            if override is None:
                returned = _documented_returns(docstring)
            else:
                returned = list(override)
            if returned == [()] and node.name in SPECIAL_METHOD_RETURNS:
                # Return type fixed by the Python data model
                alternatives = [SPECIAL_METHOD_RETURNS[node.name]]
            elif override is None and _returns_nothing(node):
                # No returned value: the code wins over a documented return
                alternatives = ["None"]
            else:
                alternatives = [
                    _return_hint(texts, class_names, imports, unrecognized)
                    for texts in returned
                ]
                if _returns_none_explicitly(node) and "None" not in alternatives:
                    # "return None" or "return": a case missing in the docstring
                    alternatives.append("None")
            if all(hint is not None for hint in alternatives):
                line, column = _signature_end(source, node)
                edits.append((line, column, " -> " + " | ".join(alternatives)))
        edits.extend(_container_local_edits(node, class_names, gen_dict, imports))
    if not edits and not string_annotations:
        return source
    lines = source.splitlines(keepends=True)
    for line, column, text in sorted(edits, reverse=True):
        lines[line - 1] = lines[line - 1][:column] + text + lines[line - 1][column:]
    return _add_type_checking_imports("".join(lines), package, imports, gen_dict)


CONTAINER_BUILDERS = {"list": ast.List, "dict": ast.Dict}
"""Constructor names of the containers -> their display node"""

KWARGS_TYPE = "**"
"""Marker of a local dict unpacked as keyword arguments (dict[str, Any])"""


def _container_local_edits(function, class_names, gen_dict, imports):
    """Annotations of the local containers passed to a container field.

    ``list`` is invariant: ``curve_list = list()`` filled with segments is
    inferred as ``list[Segment]``, which is rejected by a ``list[Line]`` field
    (``SurfLine(line_list=curve_list)``). The first assignment of such a local
    is annotated with the field type (``curve_list: list[Line] = list()``),
    when it builds the container (empty or literal). A local passed to fields
    of different types is left unchanged. A local dict unpacked as keyword
    arguments (``line.plot(**kwargs)``) is annotated ``dict[str, Any]``.

    Parameters
    ----------
    function : ast.FunctionDef
        Function whose locals are annotated
    class_names : dict
        {class name: name in gen_dict}
    gen_dict : dict
        Generation dictionary (contains all the csv data)
    imports : dict
        Updated with the names of the hints to import (name -> (module, name))

    Returns
    -------
    edits : list
        (line, column, text) insertions
    """
    nodes = list(_walk_scope(function))
    hints = {}  # local name -> set of field types
    unpacked = set()  # local names unpacked as keyword arguments (**name)
    for node in nodes:
        if not isinstance(node, ast.Call):
            continue
        for keyword in node.keywords:
            if keyword.arg is None and isinstance(keyword.value, ast.Name):
                unpacked.add(keyword.value.id)
        if not isinstance(node.func, ast.Name) or node.func.id not in class_names:
            continue
        for keyword in node.keywords:
            if keyword.arg is None or not isinstance(keyword.value, ast.Name):
                continue
            field_type = _field_type(class_names[node.func.id], keyword.arg, gen_dict)
            if field_type and field_type[0] in "[{" and field_type not in ("[]", "{}"):
                hints.setdefault(keyword.value.id, set()).add(field_type)
    # Keyword arguments gathered in a dict: its value type is the union of the
    # values (e.g. str | int), rejected by every typed parameter
    for name in unpacked:
        hints.setdefault(name, set()).add(KWARGS_TYPE)
    if not hints:
        return []
    annotated = {
        node.target.id
        for node in nodes
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name)
    }
    positions = _statement_positions(function)
    assigns = {}  # name -> assignments, in source order
    for node in sorted(
        (n for n in nodes if isinstance(n, ast.Assign) and id(n) in positions),
        key=lambda n: (n.lineno, n.col_offset),
    ):
        if len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            assigns.setdefault(node.targets[0].id, []).append(node)
    edits = []
    for name, field_types in sorted(hints.items()):
        if len(field_types) != 1 or name in annotated or name not in assigns:
            continue
        field_type = next(iter(field_types))
        is_dict = field_type[0] == "{" or field_type == KWARGS_TYPE
        builder = CONTAINER_BUILDERS["dict" if is_dict else "list"]
        if not _builds_container(assigns[name][0].value, builder):
            continue  # Declared by another value (e.g. a method call)
        if field_type == KWARGS_TYPE:
            hint = "dict[str, Any]"
            imports["Any"] = ("typing", "Any")
        else:
            hint = _annotation(field_type, class_names, imports, None)
        if hint is None:
            continue
        # A declaration reaches the statements after it in its block (and in
        # the nested blocks): the assignments in another branch are annotated
        declared = []
        for node in assigns[name]:
            if not _builds_container(node.value, builder):
                continue
            if any(_dominates(positions[d], positions[id(node)]) for d in declared):
                continue
            declared.append(id(node))
            target = node.targets[0]
            edits.append((target.end_lineno, target.end_col_offset, ": " + hint))
    return edits


def _statement_positions(function):
    """{id(statement): ((id(block), index), ...)} from the function body down.

    Nested functions and classes are not entered.
    """
    positions = {}
    scopes = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)

    def visit(block, path):
        for index, statement in enumerate(block):
            if isinstance(statement, scopes):
                continue
            here = path + ((id(block), index),)
            positions[id(statement)] = here
            for field in ("body", "orelse", "finalbody"):
                visit(getattr(statement, field, []), here)
            for handler in getattr(statement, "handlers", []):
                visit(handler.body, here)
            for case in getattr(statement, "cases", []):
                visit(case.body, here)

    visit(function.body, ())
    return positions


def _dominates(first, second):
    """True if the statement at position first always runs before second:
    first comes before an enclosing statement of second in the same block."""
    if len(first) > len(second):
        return False
    if first[:-1] != second[: len(first) - 1]:
        return False
    block, index = first[-1]
    other_block, other_index = second[len(first) - 1]
    return block == other_block and index < other_index


def _walk_scope(function):
    """Nodes of a function body, without the nested functions and classes."""
    scopes = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Lambda)
    stack = list(function.body)
    while stack:
        node = stack.pop()
        if isinstance(node, scopes):
            continue
        yield node
        stack.extend(ast.iter_child_nodes(node))


def _builds_container(value, builder):
    """True for a container display, an empty constructor call (list()) or a
    dict built from keyword arguments (dict(a=1))."""
    if isinstance(value, builder):
        return True
    return (
        isinstance(value, ast.Call)
        and isinstance(value.func, ast.Name)
        and CONTAINER_BUILDERS.get(value.func.id) is builder
        and not value.args
        and (builder is ast.Dict or not value.keywords)
    )


def _field_type(class_name, field, gen_dict):
    """Documented type of a field (inherited fields included), or None."""
    while class_name in gen_dict:
        for prop in gen_dict[class_name]["properties"]:
            if prop["name"] == field:
                return prop["type"]
        class_name = gen_dict[class_name].get("mother")
    return None


LITERAL_TYPES = {
    "bool": (bool,),
    "int": (int,),
    "float": (int, float),
    "complex": (int, float, complex),
    "str": (str,),
}
"""Types of the literal defaults compatible with a builtin hint"""


def _default_matches(hint, default):
    """False if a literal default contradicts the hint (e.g. 0 for a bool)."""
    if not isinstance(default, ast.Constant) or default.value is None:
        return True
    accepted = LITERAL_TYPES.get(hint.removesuffix(" | None"))
    if accepted is None:
        return True
    value = default.value
    if isinstance(value, bool) and bool not in accepted:
        return False
    return isinstance(value, accepted)


def _section_text(docstring, section):
    """Text of a numpydoc section ("Parameters", "Returns"), or None."""
    match = re.search(
        rf"^\s*{section}\s*\n\s*-+\s*\n(.*?)(?=^\s*[A-Z][A-Za-z ]+\s*\n\s*-+\s*$|\Z)",
        docstring,
        re.DOTALL | re.MULTILINE,
    )
    return None if match is None else match.group(1)


def _section_types(docstring, section):
    """{name: documented type} of a numpydoc section ("Parameters", "Returns")."""
    text = _section_text(docstring, section)
    return {} if text is None else _entry_types(text)


def _documented_returns(docstring):
    """Alternatives of the documented returns: a tuple of documented types
    each, the alternatives being separated by a line "or" in the section."""
    text = _section_text(docstring, "Returns")
    if text is None:
        return [()]
    return [
        tuple(_entry_types(part).values())
        for part in re.split(r"^\s*or\s*$", text, flags=re.MULTILINE)
    ]


def _entry_types(text):
    """{name: documented type} of the entries of a section text."""
    types = {}
    for line in text.splitlines():
        found = re.match(r"^(\w+)\s*:\s*(\S.*)$", line.strip())
        # A documented entry is not indented more than the section
        if found and not line.startswith(" " * 8):
            types[found.group(1)] = found.group(2).strip()
    return types


def _annotation(text, class_names, imports, unrecognized):
    """Annotation of a documented type, or None (unrecognized)."""
    text = text.strip().rstrip(".")
    lowered = text.lower()
    optional = False
    for suffix in NONE_SUFFIXES:
        if lowered.endswith(suffix.lower()):
            text = text[: -len(suffix)].strip()
            lowered = text.lower()
            optional = True
    lowered = re.sub(r"\s+object$", "", lowered)
    text = re.sub(r"\s+object$", "", text)
    # Class documented by its module path ("....Classes.Output")
    path = re.fullmatch(r"\.*(?:\w+\.)*Classes(?:_new)?\.(\w+)", text)
    if path is not None:
        text = path.group(1)
        lowered = text.lower()
    hint = None
    # Containers: pyleecan notation "[X]" / "{X}" (as in the CSV files) or
    # "list of X"; the item type must be recognized
    container = (
        re.fullmatch(r"\[(.+)\]", text)
        or re.fullmatch(r"\{(.+)\}", text)
        or re.fullmatch(r"list of (.+)", text, re.IGNORECASE)
    )
    if container is not None:
        item_text = container.group(1)
        item = _annotation(item_text, class_names, imports, None)
        if item is None and item_text.endswith("s"):  # "list of floats"
            item = _annotation(item_text[:-1], class_names, imports, None)
        if item is not None and not item.endswith("| None"):
            hint = f"dict[str, {item}]" if text.startswith("{") else f"list[{item}]"
    elif re.search(r"\s+or\s+", text):
        # Union: "float or ndarray" (each alternative must be recognized)
        alternatives = [
            _annotation(part, class_names, imports, None)
            for part in re.split(r"\s+or\s+", text)
        ]
        if all(item is not None for item in alternatives):
            hint = " | ".join(dict.fromkeys(alternatives))
    elif lowered in BUILTIN_TYPES:
        hint = BUILTIN_TYPES[lowered]
    elif lowered in IMPORTED_TYPES:
        hint, (module, name) = IMPORTED_TYPES[lowered]
        imports[hint.split(".")[0]] = (module, name)
    elif text in class_names or text in NORMALIZATION_CLASS_NAMES:
        hint = NORMALIZATION_CLASS_NAMES.get(text, text)
        imports[hint] = ("class", class_names.get(hint, text))
    if hint is None:
        if unrecognized is not None:
            unrecognized[text] += 1
        return None
    return hint + " | None" if optional else hint


def _return_hint(texts, class_names, imports, unrecognized):
    """Hint of documented returns (a tuple when several), or None."""
    hints = [_annotation(text, class_names, imports, unrecognized) for text in texts]
    if not hints or any(hint is None for hint in hints):
        return None
    return hints[0] if len(hints) == 1 else f"tuple[{', '.join(hints)}]"


def _returns_nothing(function):
    """True if a function returns no value: no ``return <value>``, no yield
    (nested functions excepted), and not a stub (pass, docstring or raise
    only: an overridden method may return a value)."""
    body = [
        statement
        for statement in function.body
        if not (
            isinstance(statement, ast.Expr)
            and isinstance(statement.value, ast.Constant)
            and isinstance(statement.value.value, str)
        )
    ]
    if all(isinstance(statement, (ast.Pass, ast.Raise)) for statement in body):
        return False
    for node in _walk_scope(function):
        if isinstance(node, ast.Return) and node.value is not None:
            return False
        if isinstance(node, (ast.Yield, ast.YieldFrom, ast.Await)):
            return False
    return True


def _returns_none_explicitly(function):
    """True if a function has a ``return None`` or a bare ``return``."""
    return any(
        isinstance(node, ast.Return)
        and (
            node.value is None
            or (isinstance(node.value, ast.Constant) and node.value.value is None)
        )
        for node in _walk_scope(function)
    )


def _union_hint(texts, class_names, imports):
    """Union of documented types (an override), or None if one is unknown."""
    hints = [_annotation(text, class_names, imports, None) for text in texts]
    if any(hint is None for hint in hints):
        return None
    return " | ".join(hints)


def _signature_end(source, node):
    """(line, column) of the colon ending the def statement.

    The first ":" outside brackets after "def" (tokens: comments, strings and
    line layout do not matter, e.g. ``def f(self):  # comment``).
    """
    lines = source.splitlines(keepends=True)
    text = "".join(lines[node.lineno - 1 : node.body[0].end_lineno])
    depth = 0
    try:
        for token in tokenize.generate_tokens(io.StringIO(text).readline):
            if token.type != tokenize.OP:
                continue
            if token.string in "([{":
                depth += 1
            elif token.string in ")]}":
                depth -= 1
            elif token.string == ":" and depth == 0:
                return node.lineno + token.start[0] - 1, token.start[1]
    except tokenize.TokenError:
        pass  # Text cut in the body: the colon was not found before
    raise ValueError(f"Cannot find the end of the signature of {node.name}")


def _add_type_checking_imports(source, package, imports, gen_dict):
    """Add the imports of the hint names under ``if TYPE_CHECKING:``."""
    from pyleecan.Generator.ClassGenerator.New.class_generator import class_subpackage

    tree = ast.parse(source)
    # Names bound for the annotations: the module imports, at runtime or for
    # type checking (an import in a function body does not bind them)
    module_imports = [
        node
        for statement in tree.body
        for node in (
            statement.body if _is_type_checking_block(statement) else [statement]
        )
        if isinstance(node, (ast.Import, ast.ImportFrom))
    ]
    bound = {
        alias.asname or alias.name.split(".")[0]
        for node in module_imports
        for alias in node.names
    }
    statements = []
    for hint_name, (module, name) in sorted(imports.items()):
        if hint_name in bound:
            continue  # Already imported (at runtime or for type checking)
        if module == "class":
            target = (
                f"pyleecan.Classes_new.{class_subpackage(name, gen_dict)}."
                f"{class_module_name(name)}"
            )
            statements.append(_relative_import(target, hint_name, package))
        elif module == "numpy":
            statements.append("import numpy as np")
        elif module.startswith("pyleecan."):
            statements.append(_relative_import(module, name, package))
        else:
            statements.append(f"from {module} import {name}")
    if not statements:
        return source
    lines = source.splitlines(keepends=True)
    block = [n for n in tree.body if _is_type_checking_block(n)]
    if block:  # Existing block: add the imports to it
        end = block[0].end_lineno
        lines.insert(end, "".join(f"    {statement}\n" for statement in statements))
        return "".join(lines)
    header = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom))]
    position = header[-1].end_lineno if header else _after_docstring(tree)
    typing_import = (
        "" if "TYPE_CHECKING" in bound else "from typing import TYPE_CHECKING\n"
    )
    text = (
        typing_import
        + "\nif TYPE_CHECKING:\n"
        + "".join(f"    {statement}\n" for statement in statements)
    )
    if position < len(lines) and lines[position].strip():
        text += "\n\n"  # PEP 8: two blank lines before the next statement
    lines.insert(position, text)
    return "".join(lines)


def _relative_import(module, name, package):
    """``from <relative module> import name`` written from package."""
    package_parts = package.split(".")
    target_parts = module.split(".")
    common = 0
    while (
        common < len(package_parts)
        and common < len(target_parts)
        and package_parts[common] == target_parts[common]
    ):
        common += 1
    level = len(package_parts) - common + 1
    relative = "." * level + ".".join(target_parts[common:])
    assert resolve_name(relative, package) == module
    return f"from {relative} import {name}"


def _after_docstring(tree):
    """Line after the module docstring (0 if none)."""
    first = tree.body[0] if tree.body else None
    if (
        isinstance(first, ast.Expr)
        and isinstance(first.value, ast.Constant)
        and isinstance(first.value.value, str)
    ):
        return first.end_lineno
    return 0


def _is_type_checking_block(node):
    return (
        isinstance(node, ast.If)
        and isinstance(node.test, ast.Name)
        and node.test.id == "TYPE_CHECKING"
    )
