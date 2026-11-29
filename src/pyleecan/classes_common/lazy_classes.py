"""Lazy access to the classes of a class sub-package.

The sub-packages give their classes without importing them, so that they add
no import cycle and no import time::

    from pyleecan.Classes_pydantic.slot import SlotW11

``SlotW11`` is imported from its module (``slot.slot_w_11``) when it is read
the first time (module ``__getattr__``, PEP 562).
"""

import sys
from importlib import import_module


def lazy_classes(package, modules):
    """Module functions giving the classes of a sub-package on first access.

    Parameters
    ----------
    package : str
        Name of the sub-package (``__name__`` of its ``__init__``)
    modules : dict
        {class name: name of its module in the sub-package}

    Returns
    -------
    get_attribute : callable
        ``__getattr__`` of the sub-package
    list_attributes : callable
        ``__dir__`` of the sub-package
    """

    def get_attribute(name):
        if name not in modules:
            raise AttributeError(f"module {package!r} has no attribute {name!r}")
        cls = getattr(import_module(f"{package}.{modules[name]}"), name)
        setattr(sys.modules[package], name, cls)  # Next reads: no lookup
        return cls

    def list_attributes():
        return sorted({*vars(sys.modules[package]), *modules})

    return get_attribute, list_attributes
