"""Module name of a Pyleecan class and class lookup by name.

Only for the class names known at runtime, e.g. the ``"__class__"`` key of a
serialized object. When the class name is known when writing the code, use a
regular import instead (in a function to avoid an import cycle), that linters
and type checkers can follow::

    from ..geometry.arc1 import Arc1  # in a class module of another sub-package

The module of a class is derived from its name by ``class_module_name``
(``LamSlotWind`` -> ``lam_slot_wind``): a class must be defined in the module
named accordingly, in one of the sub-packages of its implementation package
(``machine/lam_slot_wind.py``). The sub-package of a module is
found by walking the class sub-packages (CLASS_PACKAGES), no generated table is
needed.

Each implementation package binds a ``ClassLookup`` to itself in its
``_import`` module.
"""

import re
from importlib import import_module
from keyword import iskeyword
from pathlib import Path

SPECIAL_MODULE_NAMES = {
    "Data1D": "data_1d",
    "HoleMLSRPM": "hole_m_lsrpm",
    "MachineSyRM": "machine_syrm",
    "OPdq": "op_dq",
    "OPdqf": "op_dqf",
    "OPslip": "op_slip",
    "ScalarProductL2": "scalar_product_l2",
    "SlotWLSRPM": "slot_w_lsrpm",
    "XOutput": "xoutput",
}
"""Module names that do not follow the general naming rule"""

NORMALIZATION_CLASS_NAMES = {
    "Norm_ref": "NormRef",
    "Norm_affine": "NormAffine",
    "Norm_func": "NormFunc",
    "Norm_indices": "NormIndices",
    "Norm_vector": "NormVector",
}
"""Legacy name -> name of the renamed classes (still accepted when loading)"""


CLASS_PACKAGES = (
    "electrical",
    "force",
    "geometry",
    "import_data",
    "interfaces.elmer",
    "interfaces.motorcad",
    "loss",
    "machine",
    "magnetics",
    "material",
    "mesh",
    "optimization",
    "output",
    "post",
    "scidatatool",
    "simulation",
    "slot",
    "structural",
)
"""Sub-packages holding the classes ("folder.sub_folder" for a nested one)"""

SUPPORT_CLASSES = {
    # The FEMM handlers kept in OutMagFEMM.handler_list are saved with the
    # legacy support class name
    "_FEMMHandler": ("pyleecan.interfaces.femm.femm_handler", "_FEMMHandler"),
}
"""Serialized support class names ("__class__") -> (module, class), shared
by the class packages (not generated classes)"""


def class_module_name(class_name):
    """Convert a class name to its module name, keeping acronyms together.

    No "_" before a number: "SlotW11" -> "slot_w11", "HoleM52R" -> "hole_m52r".

    Parameters
    ----------
    class_name : str
        Name of the class (e.g. "LamSlotWind", "EEC_SCIM", "SlotW11_2")

    Returns
    -------
    module_name : str
        Name of the module defining the class (e.g. "lam_slot_wind")

    Raises
    ------
    ValueError
        If no valid module name can be derived from the class name
    """
    if class_name in SPECIAL_MODULE_NAMES:
        return SPECIAL_MODULE_NAMES[class_name]
    name = re.sub(r"([A-Z]+)([A-Z][a-z])", r"\1_\2", class_name)
    name = re.sub(r"([a-z])([A-Z])", r"\1_\2", name)
    name = re.sub(r"([0-9])([A-Z][a-z])", r"\1_\2", name).lower()
    if "LUT" in class_name:
        name = re.sub(r"(^|_)lu_t(?=[a-z])", r"\1lut_", name)
    if iskeyword(name):
        name += "_"
    if not name.isidentifier():
        raise ValueError(f"Cannot derive a Python module name from {class_name!r}")
    return name


def find_module_paths(package_dir, subpackages=None):
    """Path of each class module of a class package.

    The class modules are the public modules of the class sub-packages (not of
    their own sub-folders); names starting with "_" are support modules.

    Parameters
    ----------
    package_dir : str or Path
        Folder of the class package
    subpackages : iterable of str, optional
        Names of the class sub-packages (default: CLASS_PACKAGES)

    Returns
    -------
    module_paths : dict
        {module name: "subpackage.module"} (e.g. {"arc1": "geometry.arc1"})

    Raises
    ------
    ImportError
        If a module name is defined in two sub-packages
    """
    paths = {}
    for name in sorted(CLASS_PACKAGES if subpackages is None else subpackages):
        subpackage = Path(package_dir, *name.split("."))
        if not (subpackage / "__init__.py").is_file():
            continue
        for module_file in sorted(subpackage.glob("*.py")):
            module = module_file.stem
            if module.startswith("_"):
                continue
            if module in paths:
                raise ImportError(
                    f"Class module {module!r} is defined in both "
                    f"{paths[module]!r} and '{name}.{module}'"
                )
            paths[module] = f"{name}.{module}"
    return paths


class ClassLookup:
    """Lookup of the classes of one implementation package by name.

    Parameters
    ----------
    package : str
        Name of the package holding the class sub-packages
        (e.g. "pyleecan")
    """

    def __init__(self, package):
        self.package = package
        self._module_paths = None
        self._classes = {}
        self.user_classes = {}

    def register(self, cls):
        """Make a class defined outside the package known by its name.

        The objects of the user classes can then be loaded; a class of the package
        has priority over a user class of the same name.
        """
        if not cls.__module__.startswith(self.package + "."):
            self.user_classes[cls.__name__] = cls

    def module_paths(self):
        """{module name: "subpackage.module"} of the class modules (cached)."""
        if self._module_paths is None:
            package_dir = Path(import_module(self.package).__path__[0])
            self._module_paths = find_module_paths(package_dir)
        return self._module_paths

    def module_path(self, module_name):
        """Path of a class module in the package ("arc1" -> "geometry.arc1").

        Parameters
        ----------
        module_name : str
            Name of the class module (see class_module_name)

        Returns
        -------
        path : str or None
            "subpackage.module", None if there is no such class module
        """
        return self.module_paths().get(module_name)

    def find_class(self, class_name):
        """Return the class defined in the module named after it, or None."""
        cls = self._classes.get(class_name) if type(class_name) is str else None
        if cls is None:
            cls = self._find_class(class_name)
            if cls is not None:
                self._classes[class_name] = cls
        return cls

    def _find_class(self, class_name):
        if (
            not isinstance(class_name, str)
            or not class_name.isidentifier()
            or class_name.startswith("_")
        ):
            return None
        path = self.module_path(class_module_name(class_name))
        if path is None:
            return None
        target = self.package + "." + path
        try:
            module = import_module(target)
        except ModuleNotFoundError as error:
            if error.name != target:  # Missing dependency of an existing module
                raise
            return None
        cls = getattr(module, class_name, None)
        if not isinstance(cls, type) or cls.__module__ != module.__name__:
            return None
        return cls

    def import_class(self, class_name, prop_name=""):
        """Import a Pyleecan class from its name (legacy names are accepted).

        Parameters
        ----------
        class_name : str
            Name of the class to import
        prop_name : str
            Name of the property being loaded (for the error message)

        Returns
        -------
        cls : type
            The class

        Raises
        ------
        InitUnKnowClassError
            If there is no Pyleecan class with this name
        """
        if class_name in SUPPORT_CLASSES:  # Shared by the class packages
            module_name, name = SUPPORT_CLASSES[class_name]
            return getattr(import_module(module_name), name)
        cls = self.find_class(class_name)
        if cls is None and class_name in NORMALIZATION_CLASS_NAMES:
            cls = self.find_class(NORMALIZATION_CLASS_NAMES[class_name])
        if cls is None:
            cls = self.user_classes.get(class_name)
        if cls is None:
            from pyleecan._core.errors import InitUnKnowClassError

            message = "Unknow class name " + str(class_name)
            if prop_name:
                message += " in init_dict for property " + prop_name
            else:
                message += " when loading"
            raise InitUnKnowClassError(message)
        return cls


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
