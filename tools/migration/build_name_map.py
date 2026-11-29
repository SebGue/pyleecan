"""Table old -> new name of every file of the repository (v2 layout).

Writes ``name_map.csv`` (next to this script), one row per file:

- ``category``: classes, methods, functions, gui, tests, data, ...
- ``legacy``: path(s) in the v1 layout (" + " between several files), empty for a
  file written for v2
- ``current``: path on the branch before the switch, empty for a deleted file
- ``final``: path in the v2 layout, empty for a deleted file
- ``action``: rename, inline (method in its class module), merge (several legacy
  files in one), replace (generated legacy class and CSV file replaced by the
  class module), absorb (content moved to the final file, which has its own row),
  new, keep, delete, review (to decide)

The table drives the switch (rename-only commits), and gives the paths of the
migration map. Nothing is renamed by this script:

    uv run python tools/migration/build_name_map.py [--check]

``--check`` verifies that the written table is up to date.
"""

import csv
import io
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[2]
CSV_PATH = Path(__file__).with_name("name_map.csv")
PKG = "src/pyleecan/"

# ---------------------------------------------------------------------------
# Names


SPECIAL_NAMES = {
    # GUI
    "PHoleMUD": "p_hole_ud",  # Page of the class HoleUD
    # Spelling mistakes of v1
    "end_winding_lenght": "end_winding_length",
    "test_notche_addition": "test_notch_addition",
    "MPLCanvas": "mpl_canvas",
    "MPLWidget": "mpl_widget",
}
"""Names that do not follow the rule of snake_case"""


WORDS = {
    # Words that the rule would split
    "SciDataTool": "scidatatool",
    "SyRM": "Syrm",
    "SynRM": "Synrm",
    "LUTdq": "LutDq",
    "MagElmer": "Mag_Elmer",
    "Magelmer": "Mag_Elmer",
    "magelmer": "mag_elmer",
    "FrameBar": "Frame_Bar",
    "framebar": "frame_bar",
    "BH": "Bh",
    "B(H)": "Bh",
    "b(H)": "bh",
    "b(h)": "bh",
    "HoleMLSRPM": "hole_m_lsrpm",
    "SlotWLSRPM": "slot_w_lsrpm",
    "IPace": "_ipace",
    "IPMSM": "Ipmsm",
    "SIPMSM": "Sipmsm",
    "SPMSM": "Spmsm",
}


def snake_case(name):
    """snake_case of a module or folder name, rule of the class modules.

    Acronyms kept together, no "_" before a number ("PWSlot10" -> "pw_slot10").
    """
    if name in SPECIAL_NAMES:
        return SPECIAL_NAMES[name]
    for word, replacement in WORDS.items():
        name = name.replace(word, replacement)
    for prefix in ("Ui_", "Gen_", "test_"):
        if name.startswith(prefix):
            return prefix.lower() + snake_case(name[len(prefix) :])
    for special, module in CLASS_MODULES.items():
        # A class name in a test name: the name of its module
        if re.fullmatch(rf"{special}(_[a-z].*)?", name):
            rest = name[len(special) :]
            return module + rest.lower()
    name = re.sub(r"([A-Z]+)([A-Z][a-z])", r"\1_\2", name)
    name = re.sub(r"([a-z])([A-Z])", r"\1_\2", name)
    name = re.sub(r"([0-9])([A-Z][a-z])", r"\1_\2", name)
    return re.sub(r"_+", "_", name).lower()


def class_modules():
    """{class name: "subpackage/module"} of the classes."""
    sys.path.insert(0, str(ROOT / "src"))
    from pyleecan.Classes_pydantic._import import LOOKUP
    from pyleecan.classes_common.class_info import ClassInfo  # noqa: F401
    from pyleecan.Classes_pydantic._class_info import ClassInfo as Info

    modules = {}
    for name, info in Info().get_dict().items():
        module = info["module"].split(".")
        modules[name] = "/".join(module[2:])
    assert LOOKUP.module_paths()
    return modules


CLASS_PATHS = class_modules()
CLASS_MODULES = {
    name: path.split("/")[1]
    for name, path in sorted(CLASS_PATHS.items(), key=lambda item: -len(item[0]))
    if any(char.isdigit() for char in name) or name.isupper() or "_" in name
}
LEGACY_CLASS_NAMES = {
    "Norm_ref": "NormRef",
    "Norm_affine": "NormAffine",
    "Norm_func": "NormFunc",
    "Norm_indices": "NormIndices",
    "Norm_vector": "NormVector",
}

# ---------------------------------------------------------------------------
# Functions

U = "utils/"
S = "scidatatool/utils/"
C = "converter/utils/"
IO = "_core/io/"
FUNCTIONS = {
    # current (Functions_pydantic): (final, legacy files)
    "load.py": (IO + "load.py", ["load.py"]),
    "save.py": (IO + "save.py", ["save.py"]),
    "Load/__init__.py": (IO + "__init__.py", ["Load/__init__.py"]),
    "Load/load_json.py": (IO + "load_json.py", ["Load/load_json.py"]),
    "Load/load_array.py": (IO + "load_array.py", ["Load/load_array.py"]),
    "Save/save_json.py": (IO + "save_json.py", ["Save/save_json.py"]),
    "Save/save_array.py": (IO + "save_array.py", ["Save/save_array.py"]),
    "Load/retrocompatibility.py": ("+" + IO + "retrocompatibility.py", []),
    # Deleted with the new file format (Step 8)
    "Load/load_hdf5.py": (IO + "load_hdf5.py", ["Load/load_hdf5.py"]),
    "Load/load_pkl.py": (IO + "load_pkl.py", ["Load/load_pkl.py"]),
    "Save/save_hdf5.py": (IO + "save_hdf5.py", ["Save/save_hdf5.py"]),
    "Save/save_pkl.py": (IO + "save_pkl.py", ["Save/save_pkl.py"]),
    "FEMM/__init__.py": ("interfaces/femm/__init__.py", ["FEMM/__init__.py"]),
    "FEMM/femm_pyleecan.py": ("interfaces/femm/femm_pyleecan.py", "FEMM/*"),
    "FEMM/get_mesh_data_FEMM.lua": (
        "interfaces/femm/get_mesh_data_femm.lua",
        ["FEMM/get_mesh_data_FEMM.lua"],
    ),
    "FEMM/get_mesh_results_FEMM.lua": (
        "interfaces/femm/get_mesh_results_femm.lua",
        ["FEMM/get_mesh_results_FEMM.lua"],
    ),
    "GMSH/__init__.py": ("interfaces/gmsh/__init__.py", ["GMSH/__init__.py"]),
    "GMSH/gmsh_pyleecan.py": ("interfaces/gmsh/gmsh_pyleecan.py", "GMSH/*"),
    "Plot/Pyvista/pv_plotter_pyleecan.py": (
        "interfaces/pyvista/pv_plotter_pyleecan.py",
        "Plot/Pyvista/*",
    ),
    "Plot/__init__.py": (U + "plot.py", ["Plot/__init__.py"]),
    "utils/geometry.py": (
        U + "geometry.py",
        [
            "Geometry/inter_line_circle.py",
            "Geometry/inter_line_line.py",
            "Geometry/inter_circle_circle.py",
            "Geometry/circle_from_3_points.py",
            "Geometry/comp_flower_arc.py",
            "Geometry/comp_surface_num.py",
            "Geometry/cut_lines_between_angle.py",
        ],
    ),
    "Winding/gen_phase_list.py": (
        U + "gen_phase_list.py",
        ["Winding/gen_phase_list.py"],
    ),
    "Converter/rule_functions.py": (C + "rule_functions.py", []),
    "SciDataTool/Plot/__init__.py": (
        S + "plot/__init__.py",
        ["SciDataTool/Plot/__init__.py"],
    ),
    "SciDataTool/dqh_transformation.py": (
        S + "dqh_transformation.py",
        ["Electrical/dqh_transformation.py", "Electrical/dqh_transformation_freq.py"],
    ),
    "SciDataTool/conversions.py": (
        S + "conversions.py",
        ["SciDataTool/conversions.py", "Structural/conversions.py"],
    ),
}
"""The functions modules not placed by a rule (see the backlog, "Repository
layout"); a final path starting with "@" is at the root of the repository"""
for _name in (
    "get_path_binary",
    "init_environment",
    "init_fig",
    "labels",
    "make_ndarray_equal",
    "path_tools",
):
    FUNCTIONS[f"utils/{_name}.py"] = (f"{U}{_name}.py", [f"{_name}.py"])

DELETED_FUNCTIONS = {
    "Load/import_class.py",
    "Save/__init__.py",
    "check_parent.py",
    "get_logger.py",
}
"""No place in v2: functions replaced by the class lookup, the container arguments
and the context logger"""

CORE = {
    # current: (final, legacy)
    "Classes_pydantic/_pyleecan_model.py": ("_core/pyleecan_model.py", ""),
    "Classes_pydantic/_legacy_model.py": ("_core/legacy_model.py", ""),
    "Classes_pydantic/_import.py": ("+_core/class_lookup.py", ""),
    "Classes_pydantic/_class_info.py": ("+_core/class_info.py", ""),
    "Classes_pydantic/__init__.py": ("", ""),
    "classes_common/__init__.py": ("_core/__init__.py", ""),
    "classes_common/femm_handler.py": (
        "interfaces/femm/femm_handler.py",
        "Classes/_FEMMHandler.py",
    ),
    "classes_common/retrocompatibility.py": (
        IO + "retrocompatibility.py",
        "Functions/Load/retrocompatibility.py",
    ),
    "classes_common/check.py": ("_core/check.py", "Classes/_check.py"),
}
"""Support modules (``parents.py`` goes with the legacy layer, Step 5)"""

# ---------------------------------------------------------------------------
# Tests

TEST_FOLDERS = {
    "Methods/Converter": "converter",
    "Methods/Frame": "machine",
    "Methods/Geometry": "geometry",
    "Methods/Import": "import_data",
    "Methods/Machine": "machine",
    "Methods/Mesh/Interpolation": "mesh",
    "Methods/Mesh/Mesh": "mesh",
    "Methods/Mesh/Solution": "mesh",
    "Methods/Mesh": "mesh",
    "Methods/Simulation": "simulation",
    "Methods/Slot": "slot",
    "Functions": "utils",
    "Classes": "core",
    "Plot/LamHole": "plot/lam_hole",
    "Plot/LamSlotMulti": "plot/lam_slot_multi",
    "Plot/LamWind": "plot/lam_wind",
    "Plot": "plot",
    "Simulation": "simulation",
    "Validation": "validation",
    "GUI": "gui",
    "Tutorials": "tutorials",
}
"""Folder of Tests/New -> folder of tests/ (the longest one that matches)"""

TEST_FILES = {
    "Functions/test_save_load.py": "core/test_save_load.py",
    "Functions/test_save_load_array.py": "core/test_save_load_array.py",
    "Functions/test_import_class.py": "",
    "Methods/Converter/test_slotW23_H1.py": "",
    "Functions/test_retrocompatibility.py": "core/test_retrocompatibility.py",
    "Functions/test_gmsh.py": "interfaces/test_gmsh.py",
    "Functions/test_gmsh2.py": "interfaces/test_gmsh2.py",
    "Functions/test_dqh_transformation.py": "scidatatool/test_dqh_transformation.py",
    "Functions/test_dqh_transformation_freq.py": (
        "scidatatool/test_dqh_transformation_freq.py"
    ),
    "__init__.py": "__init__.py",
    "conftest.py": "conftest.py",
    "find.py": "find.py",
    "Functions/__init__.py": "",
    "Classes/__init__.py": "",
    "_test_paths.py": "_test_paths.py",
    "test_absolute_imports.py": "repository/test_absolute_imports.py",
    "test_python_versions.py": "repository/test_python_versions.py",
    "test_vendor.py": "repository/test_vendor.py",
    "test_config_dict.py": "utils/test_config_dict.py",
    "test_elec_pwm_dqh.py": "electrical/test_elec_pwm_dqh.py",
    "test_geometry_review.py": "geometry/test_geometry_review.py",
    "test_implicit_none_returns.py": "slot/test_implicit_none_returns.py",
    "test_lam_label.py": "machine/test_lam_label.py",
    "test_notch_container.py": "machine/test_notch_container.py",
    "test_phase2_containers.py": "machine/test_containers.py",
    "test_hand_written_methods.py": "slot/test_hole_m_lsrpm_magnets.py",
    "test_field_missing_error.py": "core/test_field_missing_error.py",
    "test_migration_tool.py": "repository/test_migration_tool.py",
    "test_migration_classes.py": "repository/test_migration_classes.py",
    "Benchmark/benchmark_backends.py": "",
    "Benchmark/__init__.py": "",
    "Cross/__init__.py": "",
    "Cross/test_cross_implementations.py": "",
    "Cross/test_validation_errors.py": "",
    "Cross/test_load_legacy.py": "",
    "test_logger_context.py": "core/test_logger_context.py",
    "test_legacy_layers.py": "core/test_legacy_layers.py",
    "test_classes_common.py": "core/test_classes_common.py",
    "test_lazy_classes.py": "core/test_lazy_classes.py",
    "test_type_checking_members.py": "",
    "test_class_backends.py": "core/test_every_class.py",
    "test_functions_pydantic.py": "core/test_load_machines.py",
    "test_normalization_retrocompatibility.py": (
        "scidatatool/test_normalization_retrocompatibility.py"
    ),
    "test_container_or_parent.py": "",
    "test_comp_mtpa_deprecated.py": "",
}
"""Tests placed one by one ("": deleted with the code tested, or with the legacy
code it compares to). The other
Tests/New/test_*.py test the generators and go with them."""

NO_TEST_MODULES = {
    # Same final name as another test: renamed
    "Methods/Mesh/Interpolation/test_interpolation.py": "mesh/test_interpolation.py",
}

# ---------------------------------------------------------------------------


def tracked():
    out = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return [line for line in out.splitlines() if line]


def key(path):
    """Name compared between the legacy and the current trees."""
    return re.sub(r"[^a-z0-9/.]", "", path.lower())


def snake_path(path):
    """Every folder and the file in snake_case (the extension in lowercase)."""
    parts = PurePosixPath(path).parts
    names = [snake_case(part) for part in parts[:-1]]
    stem, dot, extension = parts[-1].partition(".")
    if stem.startswith("__"):
        return "/".join([*names, parts[-1]])
    return "/".join([*names, snake_case(stem) + dot + extension])


def build():
    files = tracked()
    rows = []
    placed = set()  # Legacy and current files having a row

    def add(category, legacy, current, final, action):
        legacy = [legacy] if isinstance(legacy, str) else list(legacy)
        legacy = [path for path in legacy if path]
        placed.update(legacy)
        if current:
            placed.add(current)
        rows.append((category, " + ".join(legacy), current, final, action))

    def under(folder):
        return [path for path in files if path.startswith(folder)]

    # --- classes and their methods
    legacy_methods = {}
    for path in under(PKG + "Methods/"):
        parts = path.split("/")
        if not path.endswith("__init__.py") and path.endswith(".py"):
            legacy_methods[key("/".join(parts[4:]))] = path
    moved = defaultdict(list)  # (class, method) -> legacy functions moved there
    from pyleecan.Generator.ClassGenerator.New.moved_functions import MOVED_FUNCTIONS

    for module, specs in MOVED_FUNCTIONS.items():
        source = PKG + "Functions/" + module.replace(".", "/") + ".py"
        for spec in (specs,) if hasattr(specs, "method") else specs:
            for method in (spec.method, "_" + spec.method):
                moved[spec.class_name, method].append(source)
    class_of_module = {path: name for name, path in CLASS_PATHS.items()}
    final_class = {}
    for path in under(PKG + "Classes_pydantic/"):
        relative = path[len(PKG + "Classes_pydantic/") :]
        if path[len(PKG) :] in CORE:
            continue
        if relative.endswith("__init__.py"):
            add("classes", "", path, PKG + relative, "rename")
            continue
        name = class_of_module[relative[: -len(".py")]]
        final_class[name] = PKG + relative
        csv_files = [
            p
            for p in under(PKG + "Generator/ClassesRef/")
            if PurePosixPath(p).stem
            in (name, *[k for k, v in LEGACY_CLASS_NAMES.items() if v == name])
        ]
        legacy = [
            p
            for p in under(PKG + "Classes/")
            if PurePosixPath(p).stem
            in (name, *[k for k, v in LEGACY_CLASS_NAMES.items() if v == name])
            and p.count("/") == 3
        ]
        add("classes", [*csv_files, *legacy], path, PKG + relative, "replace")
    for path in under(PKG + "Methods_new/"):
        parts = path.split("/")
        if path.endswith("__init__.py") or not path.endswith(".py"):
            add("methods", "", path, "", "delete")
            continue
        class_name, method = parts[4], "/".join(parts[4:])
        legacy = legacy_methods.get(key(method), "") or [
            p for p in moved[class_name, PurePosixPath(method).stem] if p in files
        ]
        name = LEGACY_CLASS_NAMES.get(class_name, class_name)
        add(
            "methods",
            legacy,
            path,
            final_class.get(name, ""),
            "inline" if name in final_class else "review",
        )
    for path in under(PKG + "Methods/"):
        if path not in placed:
            add("methods", path, "", "", "delete")

    # --- core
    for path in [
        *under(PKG + "classes_common/"),
        *[PKG + p for p in CORE if p.startswith("Classes_pydantic")],
    ]:
        relative = path[len(PKG) :]
        if relative in CORE:
            final, legacy = CORE[relative]
            if final.startswith("+"):
                add("core", "", path, PKG + final[1:], "absorb")
                continue
            add(
                "core",
                PKG + legacy if legacy else "",
                path,
                PKG + final if final else "",
                "delete" if not final else "rename" if legacy else "new",
            )
        else:
            add("core", "", path, PKG + "_core/" + PurePosixPath(path).name, "new")

    # --- functions
    functions = under(PKG + "Functions_pydantic/")
    claimed = set()
    for path in functions:
        relative = path[len(PKG + "Functions_pydantic/") :]
        text = (ROOT / path).read_text(encoding="utf-8", errors="replace")
        if relative in FUNCTIONS:
            final, legacy = FUNCTIONS[relative]
            if isinstance(legacy, str):  # Folder gathered in an interface object
                folder = legacy[:-1]
                legacy = [
                    p[len(PKG + "Functions/") :]
                    for p in under(PKG + "Functions/" + folder)
                    if p.endswith(".py")
                    and not p.endswith("__init__.py")
                    and "/" not in p[len(PKG + "Functions/" + folder) :]
                ]
            legacy = [PKG + "Functions/" + p for p in legacy]
            if final.startswith("+"):
                add("functions", "", path, PKG + final[1:], "absorb")
                continue
            final = final[1:] if final.startswith("@") else PKG + final
            claimed.update(legacy)
            add(
                "functions",
                legacy,
                path,
                final,
                "merge" if len(legacy) > 1 else "rename" if legacy else "new",
            )
        elif (
            relative in DELETED_FUNCTIONS
            or "DeprecationWarning" in text  # Deprecated functions and aliases
        ):
            add("functions", "", path, "", "delete")
        elif relative.startswith("SciDataTool/") and relative.endswith(".py"):
            add(
                "functions",
                legacy_function(files, relative, claimed),
                path,
                PKG + S + snake_path(relative[len("SciDataTool/") :]),
                "rename",
            )
        elif relative.startswith("Converter/MotorCAD/"):
            add(
                "functions",
                legacy_function(files, relative, claimed),
                path,
                PKG
                + C
                + snake_path(relative[len("Converter/") :]).replace(
                    "motor_cad", "motorcad"
                ),
                "rename",
            )
        elif relative.endswith("__init__.py"):
            add("functions", "", path, "", "delete")
        else:
            add("functions", "", path, "", "review")
    for path in under(PKG + "Functions/"):
        if path not in placed and path.split("Functions/")[1] not in (
            "GUI/log_error.py",
            "Plot/set_plot_gui_icon.py",
        ):
            vendored = re.match(PKG + r"Functions/_(smoot|swat_em)/", path)
            if vendored:
                continue
            add("functions", path, "", "", "delete")

    # --- vendored code
    for path in under(PKG + "_vendor/"):
        relative = path[len(PKG + "_vendor/") :]
        name = PurePosixPath(path).name
        folder = relative.split("/")[0]
        legacy = [
            p
            for p in (
                f"{PKG}Classes/_{folder}/{name}",
                f"{PKG}Functions/_{folder}/{name}",
            )
            if p in files
        ]
        add("vendor", legacy, path, path, "keep" if legacy else "new")

    # --- GUI
    legacy_gui = {key(p[len(PKG + "GUI/") :]): p for p in under(PKG + "GUI/")}
    moved_gui = {
        "Tools/log_error.py": PKG + "Functions/GUI/log_error.py",
        "Tools/set_plot_gui_icon.py": PKG + "Functions/Plot/set_plot_gui_icon.py",
    }
    for path in under(PKG + "GUI_pydantic/"):
        relative = path[len(PKG + "GUI_pydantic/") :]
        legacy = legacy_gui.get(key(relative), moved_gui.get(relative, ""))
        if "/DClassGenerator/" in path:
            add("gui", legacy, path, "", "delete")
            continue
        add(
            "gui",
            legacy,
            path,
            PKG + "gui/" + snake_path(relative),
            "rename" if legacy else "new",
        )
    for path in under(PKG + "GUI/"):
        if path in placed:
            continue
        relative = path[len(PKG + "GUI/") :]
        if relative.startswith("Resources/"):
            # Images keep their name: it is the key of the Qt resources
            final = PKG + "gui/resources/" + relative[len("Resources/") :]
            add("gui", path, "", final, "rename")
        else:
            add("gui", path, "", "", "delete")

    # --- data
    for path in under(PKG + "Data/"):
        relative = path[len(PKG + "Data/") :]
        folder, _, name = relative.partition("/")
        add("data", path, path, f"{PKG}data/{folder.lower()}/{name}", "rename")

    # --- generators
    for path in under(PKG + "Generator/"):
        if path in placed:
            continue
        if "/ClassGenerator/New/" in path:
            add("generator", "", path, "", "review")
        else:
            add("generator", path, "", "", "delete")

    # --- tests
    legacy_tests = {
        key(p[len("Tests/") :]): p
        for p in under("Tests/")
        if not p.startswith("Tests/New/")
    }
    for path in under("Tests/New/"):
        relative = path[len("Tests/New/") :]
        legacy = legacy_tests.get(key(relative), "")
        if relative in TEST_FILES or relative in NO_TEST_MODULES:
            final = TEST_FILES.get(relative, NO_TEST_MODULES.get(relative))
            add(
                "tests",
                legacy,
                path,
                "tests/" + final if final else "",
                ("rename" if legacy else "new") if final else "delete",
            )
            continue
        if "/" not in relative:
            add("tests", legacy, path, "", "delete")  # Tests of the generators
            continue
        if relative.endswith("/__init__.py"):
            text = (ROOT / path).read_text(encoding="utf-8")
            if not any(line.strip() and not line.startswith("#") for line in text.splitlines()):
                add("tests", "", path, "", "delete")  # Empty (importlib mode)
                continue
        folder = max(
            (f for f in TEST_FOLDERS if relative.startswith(f + "/")),
            key=len,
            default=None,
        )
        if folder is None:
            add("tests", legacy, path, "", "review")
            continue
        rest = snake_path(relative[len(folder) + 1 :])
        add(
            "tests",
            legacy,
            path,
            f"tests/{TEST_FOLDERS[folder]}/{rest}",
            "rename" if legacy else "new",
        )
    for path in under("Tests/Data/"):
        relative = path[len("Tests/Data/") :]
        folder, _, name = relative.rpartition("/")
        add(
            "tests",
            path,
            path,
            "tests/data/" + (snake_path(folder + "/x")[:-1] if folder else "") + name,
            "rename",
        )
    for path in under("Tests/"):
        if path not in placed:
            add("tests", path, "", "", "delete")

    # --- documentation, tutorials, executable
    for path in under("Tutorials/"):
        relative = path[len("Tutorials/") :]
        folder, _, name = relative.rpartition("/")
        final = "tutorials/" + (snake_path(folder + "/x")[:-1] if folder else "")
        final += snake_path(name) if name.endswith((".ipynb", ".py")) else name
        add("docs", path, path, final, "rename")
    for path in under("Doc/"):
        relative = path[len("Doc/") :]
        folder, _, name = relative.rpartition("/")
        final = "docs/" + (snake_path(folder + "/x")[:-1] if folder else "")
        final += snake_path(name) if name.endswith((".ipynb", ".py")) else name
        add("docs", path, path, final, "rename")
    for path in under("Exe_gen/"):
        add(
            "tools",
            path,
            path,
            "tools/exe/" + PurePosixPath(path).name.lower(),
            "rename",
        )
    for path in under("docs/") + under("tools/"):
        add("docs" if path.startswith("docs/") else "tools", "", path, path, "keep")

    # --- root of the package and of the repository
    for path in files:
        if path in placed or path.startswith(
            (PKG + "Classes/", PKG + "Functions/", PKG + "GUI/")
        ):
            continue
        if path in (PKG + "run_GUI.py",):
            add("package", path, path, PKG + "run_gui.py", "rename")
        elif path in ("pytest.ini", ".pylintrc", "MANIFEST.in"):
            add("repository", path, path, "", "delete")
        elif path.startswith(PKG + "tmp"):
            add("package", path, path, "", "delete")
        elif path.startswith(PKG):
            add("package", path, path, path, "keep")
        else:
            add("repository", path, path, path, "keep")
    for path in files:
        if path not in placed:  # Legacy support modules
            add("classes", path, "", "", "delete")
    return rows


def legacy_function(files, relative, claimed):
    """Legacy module of a functions module kept one to one."""
    wanted = key(relative)
    for path in files:
        if path.startswith(PKG + "Functions/") and path not in claimed:
            if key(path[len(PKG + "Functions/") :]) == wanted:
                return path
    return ""


KEPT_CAPITALS = re.compile(
    r"^(README|LICENSE|CHANGELOG|CLAUDE|CODE_OF_CONDUCT|CONTRIBUTING|VENDORED)(\.md)?$"
)


def problems(rows):
    """Unplaced or duplicated files, collisions and capitals of the final names."""
    errors = []
    placed = Counter()
    targets = defaultdict(list)
    for category, legacy, current, final, action in rows:
        for path in {*filter(None, legacy.split(" + ")), *filter(None, [current])}:
            placed[path] += 1
        if final and action not in ("inline", "absorb"):
            targets[final.lower()].append(current or legacy)
        if final and category not in ("data",):
            parts = PurePosixPath(final).parts
            folders, name = parts[:-1], parts[-1]
            if any(folder != folder.lower() for folder in folders) and not (
                "gui/resources/" in final
            ):
                errors.append(f"capital in a folder: {final}")
            if (
                name.endswith((".py", ".ui", ".ipynb"))
                and name != name.lower()
                and not KEPT_CAPITALS.match(name)
            ):
                errors.append(f"capital in a name: {final}")
    for path in tracked():
        if not placed[path]:
            errors.append(f"not placed: {path}")
    for target, sources in targets.items():
        if len(sources) > 1:
            errors.append(f"collision on {target}: {sources}")
    return errors


def render(rows):
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["category", "legacy", "current", "final", "action"])
    writer.writerows(sorted(rows))
    return buffer.getvalue()


def main():
    rows = build()
    errors = problems(rows)
    for error in errors:
        print(error)
    print(Counter(row[4] for row in rows))
    if "--check" in sys.argv:
        if CSV_PATH.read_text(encoding="utf-8") != render(rows):
            errors.append("name_map.csv is not up to date")
            print(errors[-1])
    else:
        CSV_PATH.write_text(render(rows), encoding="utf-8", newline="")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
