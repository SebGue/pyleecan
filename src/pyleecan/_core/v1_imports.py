"""Errors of the v1 imports, naming the v2 ones.

No v1 import works: ``from pyleecan.Classes.SlotW11 import SlotW11`` raises an error
giving ``from pyleecan.slot import SlotW11``. The finder is the last of
``sys.meta_path``: it is asked only when an import of pyleecan is about to fail.

``v1_imports.json`` is written from the map of the migration tool by
``tools/migration/build_v1_imports.py``.
"""

import json
import sys
from functools import cache
from importlib.abc import Loader, MetaPathFinder
from importlib.machinery import ModuleSpec
from importlib.resources import files

MODULES = ("default_config_dict", "loggers", "run_GUI")
"""v1 modules of the root of pyleecan which do not exist in v2 (the others are packages)"""
ROOTS = ("Classes", "Functions", "GUI", "Generator", "Methods", *MODULES)
"""v1 modules and packages of pyleecan which do not exist in v2"""

HELP = (
    "Convert the code with the migration tool (tools/migration, pyleecan-migrate), "
    'or stay on v1: pip install "pyleecan<2".'
)
"""End of the error message of a v1 import"""
MAX_NAMES = 8
"""Names listed for a module, at most"""


class V1ImportError(ModuleNotFoundError):
    """A pyleecan v1 import, with the v2 import to use."""


@cache
def v1_names():
    """{v1 module: {name: what to use in v2}} ("*": the module itself)."""
    path = files("pyleecan._core").joinpath("v1_imports.json")
    return json.loads(path.read_text(encoding="utf-8"))


@cache
def v1_packages():
    """v1 packages holding the modules of ``v1_names``."""
    packages = {f"pyleecan.{root}" for root in ROOTS if root not in MODULES}
    for module in v1_names():
        package = module
        while package.count(".") > 2:
            package = package.rpartition(".")[0]
            packages.add(package)
    return packages


def is_v1(module):
    """True for a name of the v1 modules of pyleecan."""
    parts = module.split(".")
    return len(parts) > 1 and parts[0] == "pyleecan" and parts[1] in ROOTS


def v1_message(module, name=None):
    """Message for the import of a v1 module, or of a name of it."""
    names = v1_names().get(module, {})
    if name is not None and name not in names:
        # A module imported from its package (from pyleecan.Classes import SlotW11)
        return v1_message(f"{module}.{name}")
    imported = module
    if name is not None:
        imported, names = f"{module}.{name}", {name: names[name]}
    lines = [f"{imported} is a pyleecan v1 import, it does not exist in v2."]
    main = imported.rpartition(".")[2]
    listed = sorted(names.items(), key=lambda item: item[0] != main)
    for v1, v2 in listed[:MAX_NAMES]:
        lines.append(f"  {v2}" if v1 == "*" else f"  {v1}: {v2}")
    if len(names) > MAX_NAMES:
        lines.append(f"  ... ({len(names)} names)")
    if not names and imported not in v1_packages():
        lines.append("  Not a public name of v1; if it is yours, convert it too.")
    return "\n".join([*lines, HELP])


class _V1Package(Loader):
    """Loader of a v1 package without content.

    Importing one of its modules looks for the package first, the error is raised for the module.
    """

    def create_module(self, spec):
        """Default module."""
        return None

    def exec_module(self, module):
        """Module whose names raise the error of the v1 import."""

        def missing(name):
            # Asked by the import system and by inspection tools, not by the user
            if name.startswith("__") and name != "__all__":  # import *
                raise AttributeError(name)
            raise V1ImportError(
                v1_message(module.__name__, name), name=f"{module.__name__}.{name}"
            )

        module.__getattr__ = missing


class V1Finder(MetaPathFinder):
    """Raises the errors of the v1 imports."""

    def find_spec(self, fullname, path=None, target=None):
        """Package of v1 (its names raise an error), error for a module of v1."""
        if not is_v1(fullname):
            return None
        if fullname in v1_packages():
            return ModuleSpec(fullname, _V1Package(), is_package=True)
        raise V1ImportError(v1_message(fullname), name=fullname)


def install():
    """Add the finder (once)."""
    if not any(isinstance(finder, V1Finder) for finder in sys.meta_path):
        sys.meta_path.append(V1Finder())
