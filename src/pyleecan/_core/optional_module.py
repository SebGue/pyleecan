"""Modules imported when they are used."""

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

    def _load(self):
        try:
            return super()._load()
        except ImportError as error:
            raise ImportError(
                f"{self._name} is needed: pip install pyleecan[{self._extra}]",
                name=self._name,
            ) from error

    def __repr__(self):
        return f"OptionalModule({self._name!r}, {self._extra!r})"
