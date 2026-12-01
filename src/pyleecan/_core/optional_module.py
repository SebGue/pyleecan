"""Optional dependencies, imported when they are used."""

from importlib import import_module


class OptionalModule:
    """Module of an optional dependency.

    ``gmsh = OptionalModule("gmsh", "gmsh")`` is used as the module: it is imported by the
    first access to one of its names.

    Parameters
    ----------
    name : str
        Name of the module
    extra : str
        Extra of pyleecan which installs it
    """

    def __init__(self, name, extra):
        self._name, self._extra = name, extra

    def _load(self):
        try:
            return import_module(self._name)
        except ImportError as error:
            raise ImportError(
                f"{self._name} is needed: pip install pyleecan[{self._extra}]",
                name=self._name,
            ) from error

    def __getattr__(self, name):
        if name.startswith("__"):  # Inspection tools, copies
            raise AttributeError(name)
        return getattr(self._load(), name)

    def __repr__(self):
        return f"OptionalModule({self._name!r}, {self._extra!r})"
