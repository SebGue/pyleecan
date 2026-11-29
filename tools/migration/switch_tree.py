"""Tree of the repository in the v2 layout (switch, Phase 2 Step 4).

``build_tree()`` gives {path: content} of the files after the switch, from the files
of the last commit (``name_map.csv``): files moved, module names rewritten, the few modules
depending on the layout edited (``EDITS``, ``REPLACED``), legacy code dropped.

    uv run python tools/migration/switch_tree.py <empty folder>   # write the tree

The history (rename-only commits) is built by ``switch_history.py``.
"""

import ast
import csv
import io
import re
import subprocess
import sys
from functools import cache
from pathlib import Path

from pyleecan_migration.convert import MigrationMap, convert_notebook

ROOT = Path(__file__).resolve().parents[2]
NAMES = "tools/migration/name_map.csv"
PKG = "src/pyleecan/"
OLD_MODULES = (
    "pyleecan.Classes_pydantic",
    "pyleecan.Functions_pydantic",
    "pyleecan.GUI_pydantic",
    "pyleecan.classes_common",
    "Tests.New",
)



def git(*args, data=None, cwd=ROOT, **kwargs):
    """Output (bytes) of a git command."""
    return subprocess.run(
        ["git", *args], cwd=cwd, input=data, capture_output=True, check=True, **kwargs
    ).stdout


def list_tree(revision="HEAD", cwd=ROOT):
    """{path: blob} of a commit."""
    entries = git("ls-tree", "-r", "-z", revision, cwd=cwd).decode("utf-8").split("\0")
    return {entry.split("\t")[1]: entry.split()[2] for entry in entries if entry}


def read_blobs(blobs, cwd=ROOT):
    """{blob: content} as stored by git (no conversion of the line endings)."""
    blobs = sorted(set(blobs))
    data = git("cat-file", "--batch", data="\n".join(blobs).encode() + b"\n", cwd=cwd)
    contents, position = {}, 0
    for blob in blobs:
        end = data.index(b"\n", position)
        size = int(data[position:end].split()[2])
        contents[blob] = data[end + 1 : end + 1 + size]
        position = end + size + 2
    return contents


@cache
def committed_files():
    """{path: content} of the last commit."""
    tree = list_tree()
    contents = read_blobs(tree.values())
    return {path: contents[blob] for path, blob in tree.items()}


def read_text(path):
    return committed_files()[path].decode("utf-8").replace("\r\n", "\n")


def rows():
    return list(csv.DictReader(io.StringIO(read_text(NAMES))))


def module_name(path):
    parts = list(Path(path).with_suffix("").parts)
    if parts[0] == "src":
        parts = parts[1:]
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(parts)


def module_map(table):
    """{module of the branch: v2 module}."""
    modules = {}
    for row in table:
        current, final = row["current"], row["final"]
        if not (current.endswith(".py") and final.endswith(".py")):
            continue
        if row["action"] == "inline":
            continue
        modules[module_name(current)] = module_name(final)
    modules["pyleecan.Classes_pydantic"] = "pyleecan"
    modules["pyleecan.GUI_pydantic"] = "pyleecan.gui"
    modules["pyleecan.classes_common"] = "pyleecan._core"
    modules["Tests.New"] = "tests"
    # Folders without __init__ of their own (namespace packages)
    for old, new in list(modules.items()):
        while "." in old and "." in new:
            old, _, last = old.rpartition(".")
            new, _, new_last = new.rpartition(".")
            if old in modules or old.count(".") < 2:
                break
            modules[old] = new
    return modules


class Rewriter:
    """Module names of the branch -> v2 module names, in the source of a module."""

    def __init__(self, modules):
        self.modules = modules
        pattern = "|".join(re.escape(old) for old in OLD_MODULES)
        self.dotted = re.compile(rf"\b(?:{pattern})(?:\.[A-Za-z_]\w*)*")

    def name(self, dotted):
        """v2 name of a dotted name (longest known module)."""
        parts = dotted.split(".")
        for size in range(len(parts), 0, -1):
            module = ".".join(parts[:size])
            if module in self.modules:
                return ".".join([self.modules[module], *parts[size:]])
        return dotted

    def rewrite(self, source):
        source = self.imports(source)
        return self.dotted.sub(lambda match: self.name(match.group(0)), source)

    def imports(self, source):
        data = source.encode("utf-8")
        offsets = [0]
        for index, value in enumerate(data):
            if value == 10:
                offsets.append(index + 1)
        edits = []
        for node in ast.walk(ast.parse(source)):
            if not isinstance(node, ast.ImportFrom) or node.level or not node.module:
                continue
            if not node.module.startswith(OLD_MODULES):
                continue
            targets = {}
            for alias in node.names:
                full = f"{node.module}.{alias.name}"
                local = alias.asname or alias.name
                if full in self.modules:  # A module imported from its package
                    package, _, name = self.modules[full].rpartition(".")
                else:
                    package, name = self.name(node.module), alias.name
                item = name if name == local else f"{name} as {local}"
                targets.setdefault(package, []).append(item)
            plain = {
                self.name(node.module): [
                    a.name + (f" as {a.asname}" if a.asname else "") for a in node.names
                ]
            }
            if targets == plain:
                continue  # The text pass is enough (the layout of the import is kept)
            indent = " " * node.col_offset
            text = ("\n" + indent).join(
                f"from {module} import {', '.join(names)}" for module, names in targets.items()
            )
            start = offsets[node.lineno - 1] + node.col_offset
            end = offsets[node.end_lineno - 1] + node.end_col_offset
            edits.append((start, end, text))
        for start, end, text in sorted(edits, reverse=True):
            data = data[:start] + text.encode("utf-8") + data[end:]
        return data.decode("utf-8")


# ---------------------------------------------------------------------------
# Modules depending on the layout

REPLACED = {
    PKG + "__init__.py": '''import os
import platform

from pyleecan.loggers import init_default_log

PACKAGE_NAME = "pyleecan"
# User folder (to store machine/materials/config)
if platform.system() == "Windows":
    USER_DIR = os.path.join(os.environ["APPDATA"], PACKAGE_NAME)
    USER_DIR = USER_DIR.replace("\\\\", "/")
else:
    USER_DIR = os.environ["HOME"] + "/.local/share/" + PACKAGE_NAME

__version__ = "{version}"

init_default_log()


def __getattr__(name):
    """Public names given on first access: ``from pyleecan import load``."""
    if name == "load":
        from pyleecan._core.io.load import load

        return load
    raise AttributeError(f"module {{__name__!r}} has no attribute {{name!r}}")


def main():
    from sys import argv

    from pyleecan.run_gui import run_GUI

    run_GUI(argv)
''',
    PKG + "errors.py": '''"""Errors of pyleecan (``from pyleecan.errors import SlotCheckError``)."""

from pyleecan._core.errors import *  # noqa: F403
''',
    PKG + "model.py": '''"""Names to write a class (``from pyleecan.model import NDArray``)."""

from pyleecan._core.legacy_model import LegacyModel as PyleecanModel
from pyleecan._core.pyleecan_model import Complex, NDArray

__all__ = ["Complex", "NDArray", "PyleecanModel"]
''',
    PKG + "__main__.py": '''from sys import argv

from pyleecan.run_gui import run_GUI

if __name__ == "__main__":
    run_GUI(argv)
''',
    PKG + "definitions.py": '''from os.path import abspath, dirname, join, normpath, realpath

from matplotlib import font_manager

from pyleecan import PACKAGE_NAME, USER_DIR
from pyleecan.utils.init_environment import get_config_dict

PYTHON_DEFAULT_ENCODING = "utf-8-sig"

MAIN_DIR = dirname(realpath(__file__)).replace("\\\\", "/")
ROOT_DIR = normpath(abspath(join(MAIN_DIR, "..", ".."))).replace("\\\\", "/")

DATA_DIR = join(MAIN_DIR, "data").replace("\\\\", "/")
RESULT_DIR = join(MAIN_DIR, "Results").replace("\\\\", "/")

GUI_DIR = join(MAIN_DIR, "gui").replace("\\\\", "/")
RES_PATH = join(GUI_DIR, "resources").replace("\\\\", "/")  # Default Resouces folder name
RES_NAME = "pyleecan.qrc"  # Default Resouces file name

TEST_DIR = join(ROOT_DIR, "tests").replace("\\\\", "/")

CONF_PATH = join(USER_DIR, "main_config_dict.json")

# Matplotlib definitions
# Get a "sans-serif" font as default (works for Linux and Windows)
DEFAULT_FONT = font_manager.FontProperties(family=["sans-serif"]).get_name()
DEFAULT_COLOR_MAP = "RdBu_r"

# Load the config file (create one if it doesn't exist)
config_dict = get_config_dict()
''',
}
"""Modules written anew ("{version}": version of the package)"""

LOOKUP_BINDING = '''

LOOKUP = ClassLookup("pyleecan")
"""Lookup of the pyleecan classes"""

import_class = LOOKUP.import_class
module_path = LOOKUP.module_path


def __getattr__(name):
    """Lazy access to the classes: ``class_lookup.LamSlotWind``."""
    cls = LOOKUP.find_class(name)
    if cls is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    return cls
'''

RUN_GUI_IMPORTS = '''from pyleecan._core.io.load import load_matlib
from pyleecan.definitions import PACKAGE_NAME, ROOT_DIR, config_dict
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import DMatLib
from pyleecan.gui.resources import pixmap_dict
from pyleecan.gui.tools.gui_option.w_gui_option import WGuiOption
from pyleecan.gui.tools.machine_plot_widget import MachinePlotWidget
from pyleecan.gui.tools.sidebar_window import SidebarWindow
from pyleecan.gui.tools.w_tree_edit.w_tree_edit import WTreeEdit
'''


def _edit(text, *pairs):
    for old, new in pairs:
        if text.count(old) != 1:
            raise ValueError(f"{text.count(old)} times: {old!r}")
        text = text.replace(old, new)
    return text


def _class_info(text):
    text = _edit(
        text,
        ("    def __init__(self, package):\n", '    def __init__(self, package="pyleecan"):\n'),
    )
    return text + (
        "\n\nfrom pyleecan._core.pyleecan_model import PyleecanModel  # noqa: E402\n\n"
        'PYLEECAN_BASES = (PyleecanModel,)\n"""Bases of the classes"""\n'
    )


def _test_paths(text):
    start, end = text.index("OTHER_FOLDERS = {"), text.index("def package_modules")
    return _edit(
        text[:start]
        + 'OTHER_FOLDERS = {"_vendor", "data", "Results"}\n'
        + '"""Folders of the package without code to check"""\n\n\n'
        + text[end:],
        (
            "Path(__file__).resolve().parent.parent.as_posix()",
            "Path(__file__).resolve().parent.as_posix()",
        ),
        ('(Path(TEST_DIR) / "Data")', '(Path(TEST_DIR) / "data")'),
        ("sub-packages kept in v2 (vendored", "sub-packages (vendored"),
    )


def _conftest(text):
    """Without the fixture of the generator tests."""
    start = text.index("import pytest\n")
    text = text[:start] + text[text.index("def pytest_sessionstart") :]
    text = text[: text.index("@pytest.fixture(autouse")].rstrip() + "\n"
    return _edit(
        text,
        ("from os.path import dirname, isfile, join\n", ""),
        ("tests of the pydantic classes.", "tests."),
    )


def _run_gui(text):
    start = text.index("try:  # Import if pyleecan is installed with pip")
    end = text.index("EXT_GUI = True")
    text = text[:start] + RUN_GUI_IMPORTS + "\n" + text[end:]
    return _edit(text, ("backend_qt5agg", "backend_qtagg"))


def _retrocompatibility(text):
    return _edit(
        text,
        (
            "    # Check file version to know what to update\n",
            "    if import_class is None:\n"
            "        from pyleecan._core.class_lookup import import_class\n\n"
            "    # Check file version to know what to update\n",
        ),
    ).replace(
        "def convert_init_dict(init_dict, import_class=None):",
        "def convert_init_dict(init_dict, import_class=None):",
    )


def _retro_import(text):
    """import_class is a parameter: the local import needs another name."""
    return text.replace(
        "        from pyleecan._core.class_lookup import import_class\n\n",
        "        from pyleecan._core.class_lookup import LOOKUP\n\n"
        "        import_class = LOOKUP.import_class\n\n",
    )


EDITS = {
    PKG + "_core/class_lookup.py": lambda text: text.rstrip("\n") + "\n" + LOOKUP_BINDING,
    PKG + "_core/class_info.py": _class_info,
    PKG + "_core/io/retrocompatibility.py": lambda text: _retro_import(_retrocompatibility(text)),
    PKG + "run_gui.py": _run_gui,
    PKG + "converter/utils/rule_functions.py": lambda text: _edit(
        text,
        ('f".MotorCAD.{DEPRECATED', 'f".motorcad.{DEPRECATED'),
        ("end_winding_length as end_winding_lenght", "end_winding_length"),
        ('"end_winding_lenght": end_winding_lenght', '"end_winding_lenght": end_winding_length'),
        ('DEPRECATED_RULE_FUNCTIONS = {\n    "slotW23_H1": "slotw23_h1",\n}', "DEPRECATED_RULE_FUNCTIONS = {}"),
    ),
    PKG + "gui/dialog/d_machine_setup/s_machine_type/s_machine_type.py": lambda text: _edit(
        text, ('".GUI_pydantic.Dialog.DMachineSetup"', '".gui.dialog.d_machine_setup"')
    ),
    PKG + "magnetics/mag_femm.py": lambda text: text.replace(
        '"get_mesh_data_FEMM.lua"', '"get_mesh_data_femm.lua"'
    ).replace('"get_mesh_results_FEMM.lua"', '"get_mesh_results_femm.lua"'),
    PKG + "utils/init_environment.py": lambda text: re.sub(
        r'join\(MAIN_DIR, "Data", "(\w+)"\)',
        lambda m: f'join(MAIN_DIR, "data", "{m.group(1).lower()}")',
        text,
    ),
    "tests/_test_paths.py": _test_paths,
    "tests/conftest.py": _conftest,
    ".gitattributes": lambda text: text.replace("Tests/", "/tests/").replace(
        "Tutorials/", "/tutorials/"
    ),
    "README.md": lambda text: text.replace(
        "src/pyleecan/GUI/Resources/", "src/pyleecan/gui/resources/"
    ),
    "CLAUDE.md": lambda text: read_text("tools/migration/CLAUDE_v2.md"),
    "tools/exe/pyleecan.spec": lambda text: _edit(
        text,
        ("GUI.Dialog.DMachineSetup.DMachineSetup", "gui.dialog.d_machine_setup.d_machine_setup"),
        ("GUI.Dialog.DMatLib.DMatLib", "gui.dialog.d_mat_lib.d_mat_lib"),
        ("GUI.Tools.SidebarWindow", "gui.tools.sidebar_window"),
        ("GUI.Tools.MachinePlotWidget", "gui.tools.machine_plot_widget"),
        ("Functions.GMSH.draw_GMSH", "interfaces.gmsh.gmsh_pyleecan"),
        ("GUI.Tools.WTreeEdit.WTreeEdit", "gui.tools.w_tree_edit.w_tree_edit"),
        ("GUI.Tools.GuiOption.WGuiOption", "gui.tools.gui_option.w_gui_option"),
    ),
    "tests/data/example_post3.py": lambda text: re.sub(
        r"pyleecan.Classes.HoleM([0-9]+) import",
        lambda m: f"pyleecan.slot.hole_m{m.group(1)} import",
        text,
    ),
}
"""{final path: edit of the rewritten source}"""

LEGACY_CONTENT = {
    PKG + "gui/resources/pyleecan_rc.py": PKG + "GUI/Resources/pyleecan_rc.py",
}
"""Final files keeping the content of a legacy file"""

DATA_FOLDERS = re.compile(
    r'((?:DATA_DIR|TEST_DATA_DIR)\s*,\s*)((?:"\w+"\s*,\s*)*"\w+")(?=\s*[,)])'
)


def data_paths(text):
    """Folders of the data in lowercase (``join(DATA_DIR, "Machine", ...)``)."""

    def lower(match):
        head = match.group(1)
        test = head.startswith("TEST_DATA_DIR")
        return head + re.sub(
            r'"(\w+)"',
            lambda m: f'"{TEST_FOLDERS.get(m.group(1), m.group(1)) if test else m.group(1).lower() if m.group(1) in LIBRARY else m.group(1)}"',
            match.group(2),
        )

    text = DATA_FOLDERS.sub(lower, text)
    text = re.sub(
        r'join\(MAIN_DIR, "Data", "(\w+)"', lambda m: f'join(MAIN_DIR, "data", "{m.group(1).lower()}"', text
    )
    text = re.sub(
        r'join\(TEST_DIR, "Data"((?:, "\w+")*)',
        lambda m: 'join(TEST_DIR, "data"'
        + re.sub(r'"(\w+)"', lambda n: f'"{TEST_FOLDERS.get(n.group(1), n.group(1))}"', m.group(1)),
        text,
    )
    return text.replace('TEST_DIR + "/Data/', 'TEST_DIR + "/data/')


LIBRARY = {"Machine", "Material", "Plot", "GUI"}
TEST_FOLDERS = {}


def ui_headers(text, modules):
    """Widgets of the Qt Designer files: module of the v2 layout."""

    def header(match):
        path = re.sub(r"^(\.+|pyleecan/)", "", match.group(1)).removesuffix(".h").replace("/", ".")
        module = "pyleecan." + path.replace("GUI.", "GUI_pydantic.", 1)
        if module in modules:
            return f"<header>{modules[module]}</header>"
        return match.group(0)

    return re.sub(r"<header[^>]*>((?:\.+|pyleecan/)GUI[^<]*)</header>", header, text)


def gen_header(text):
    """Header of the gen_*.py modules of the GUI: not generated after the switch."""
    text, count = re.subn(
        r'^"""File generated according to .*?"""',
        '"""Limits and help texts of the widgets of gen_list.json.\n\n'
        'Edited by hand, until the widgets read ClassInfo (Phase 2 Step 6).\n"""',
        text,
        flags=re.S,
    )
    if count != 1:
        raise ValueError("gen header")
    return text


def build_tree():
    """{final path: content} of the repository after the switch."""
    table = rows()
    modules = module_map(table)
    rewriter = Rewriter(modules)
    version = re.search(
        r'__version__ = "([^"]+)"', read_text(PKG + "__init__.py")
    ).group(1)
    for row in table:
        if row["category"] == "tests" and row["final"].startswith("tests/data/"):
            old = row["current"][len("Tests/Data/") :].split("/")[:-1]
            new = row["final"][len("tests/data/") :].split("/")[:-1]
            TEST_FOLDERS.update(zip(old, new, strict=True))
    migration_map = MigrationMap()
    # Tests named in the comments
    test_names = re.compile(r"\bTests/[\w/]+\.py\b")
    tests = {
        row[name]: row["final"]
        for row in table
        if row["final"].startswith("tests/")
        for name in ("legacy", "current")
    }
    tree = {}
    for row in table:
        final = row["final"]
        if not final or row["action"] in ("inline", "absorb"):
            continue
        source = LEGACY_CONTENT.get(final) or row["current"] or row["legacy"].split(" + ")[0]
        content = committed_files()[source]
        if final.startswith("tutorials/") and final.endswith(".ipynb"):
            text = content.decode("utf-8").replace("\r\n", "\n")
            tree[final] = convert_notebook(text, migration_map)[0].encode("utf-8")
            continue
        if final == ".vscode/launch.json":
            content = launch(content.decode("utf-8"), table).encode("utf-8")
        if final.endswith((".py", ".ui", ".md", ".toml", ".spec", ".gitattributes")):
            text = content.decode("utf-8").replace("\r\n", "\n")
            if final.endswith(".py") and "/_vendor/" not in final:
                text = rewriter.rewrite(text)
                text = data_paths(text)
                if re.search(r"/gui/.*/gen_[^/]+\.py$", final):
                    text = gen_header(text)
                if final.startswith("tests/"):
                    text = test_names.sub(lambda m: tests.get(m.group(0), m.group(0)), text)
            elif final.endswith(".ui"):
                text = ui_headers(text, modules)
            if final in EDITS:
                text = EDITS[final](text)
            content = text.encode("utf-8")
        elif final.endswith((".json", ".csv", ".lua", ".qrc", ".css", ".txt")):
            content = content.replace(b"\r\n", b"\n")
        tree[final] = content
    for path, text in REPLACED.items():
        tree[path] = text.format(version=version).encode("utf-8") if "{version}" in text else text.encode("utf-8")
    tree["pyproject.toml"] = pyproject(tree["pyproject.toml"].decode("utf-8")).encode("utf-8")
    tree[".gitignore"] = gitignore(tree[".gitignore"].decode("utf-8")).encode("utf-8")
    for path in [p for p in tree if p.startswith("tools/migration/") and p.endswith(DROPPED_TOOLS)]:
        del tree[path]
    return tree


DROPPED_TOOLS = (
    "build_name_map.py",
    "build_migration_map.py",
    "switch_tree.py",
    "switch_history.py",
    "CLAUDE_v2.md",
)
"""Scripts of the switch, not working after it (in the history and the legacy branch);
name_map.csv is kept as the table old path -> new path"""


def pyproject(text):
    """Configuration of pytest, tox and ruff with the v2 paths."""
    markers = [
        line.strip()
        for line in read_text("pytest.ini").splitlines()
        if line.startswith("    ")
    ]
    pytest_table = (
        "[tool.pytest.ini_options]\n"
        'testpaths = ["tests"]\n'
        'pythonpath = ["."]\n'
        'addopts = ["--import-mode=importlib"]\n'
        "markers = [\n" + "".join(f'    "{marker}",\n' for marker in markers) + "]\n\n"
    )
    text = text.replace("[tool.tox]\n", pytest_table + "[tool.tox]\n", 1)
    start = text.index('            "Tests/New/Classes",')
    end = text.index("        ] },", start)
    text = text[:start] + '            "tests/core",\n            "tests/slot",\n            "tests/machine",\n' + text[end:]
    start = text.index("[tool.ruff.lint.per-file-ignores]")
    return text[:start] + (
        "[tool.ruff.lint.per-file-ignores]\n"
        '"src/pyleecan/_vendor/**" = ["TID252"]  # Vendored code: self-contained\n'
    )


def launch(text, table):
    """Configurations of VS Code whose program is kept."""
    finals = {row["current"]: row["final"] for row in table if row["current"]}

    def configuration(match):
        program = re.search(r'"program": "\$\{workspaceFolder\}/([^"]+)"', match.group(0))
        if program is None:
            return match.group(0)
        final = finals.get(program.group(1))
        return match.group(0).replace(program.group(1), final) if final else ""

    text = text.replace("\r\n", "\n")
    return re.sub(r"        \{\n(?:            .*\n)*?        \},?\n", configuration, text)


def gitignore(text):
    return (
        text.replace("src/pyleecan/Results", "/src/pyleecan/Results")
        .replace("/Tests/New/Results", "/tests/Results")
        .replace("/Tests/Results", "/tests/Results")
        .replace("/Tests/Validation/Simulation/.cache/v/cache\n", "")
        .replace("/Tests/logtest.txt\n", "")
    )


def write_tree(folder):
    """Write the tree in an empty folder, imports sorted and formatted as before."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    if any(folder.iterdir()):
        raise ValueError(f"{folder} is not empty")
    tree = build_tree()
    for path, content in tree.items():
        target = folder / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(content)
    # The packages formatted before the switch stay so (not the GUI: history)
    formatted = [
        path
        for path in tree
        if path.startswith(PKG)
        and path.endswith(".py")
        and "/gui/" not in path
        and "/_vendor/" not in path
    ]
    for start in range(0, len(formatted), 100):
        part = formatted[start : start + 100]
        for command in (["check", "-q", "--select", "I", "--fix"], ["format", "-q"]):
            subprocess.run(["ruff", *command, *part], cwd=folder, check=False)
    return tree


if __name__ == "__main__":
    print(len(write_tree(sys.argv[1])), "files")
