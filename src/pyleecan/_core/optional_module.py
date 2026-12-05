"""Modules imported when they are used, and the error naming the extra of an optional dependency."""

from importlib import import_module


class LazyModule:
    """Module imported by the first access to one of its names.

    Parameters
    ----------
    name : str
        Name of the module
    """

    def __init__(self, name: str):
        self._name = name

    def _load(self):
        return import_module(self._name)

    def __getattr__(self, name):
        if name.startswith("__"):  # Inspection tools, copies
            raise AttributeError(name)
        module = self.__dict__.get("_module")
        if module is None:
            module = self._module = self._load()
        return getattr(module, name)  # Not kept: it can be replaced in the module

    def __repr__(self):
        return f"{type(self).__name__}({self._name!r})"


class OptionalModule(LazyModule):
    """Module of an optional dependency, imported when it is used.

    ``gmsh = OptionalModule("gmsh", "gmsh")`` is used as the module.

    Parameters
    ----------
    name : str
        Name of the module
    extra : str
        Extra of pyleecan which installs it
    """

    def __init__(self, name: str, extra: str):
        super().__init__(name)
        self._extra = extra

    def __repr__(self):
        return f"OptionalModule({self._name!r}, {self._extra!r})"

    def _load(self):
        try:
            return super()._load()
        except ImportError as error:
            raise missing_module(self._name, self._extra) from error


def check_module(name: str, extra: str) -> None:
    """Import a module, or raise the error of :func:`missing_module` if it is not installed.

    Parameters
    ----------
    name : str
        Name of the module
    extra : str
        Extra of pyleecan which installs it

    Raises
    ------
    ImportError
        The module is not installed
    """
    try:
        import_module(name)
    except ImportError as error:
        raise missing_module(name, extra) from error


def missing_module(name: str, extra: str) -> ImportError:
    """Error of a module not installed, naming the extra of pyleecan which installs it.

    Parameters
    ----------
    name : str
        Name of the module
    extra : str
        Extra of pyleecan which installs it

    Returns
    -------
    error : ImportError
        Error to raise
    """
    return ImportError(f"{name} is needed: pip install pyleecan[{extra}]", name=name)
