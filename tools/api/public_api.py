"""Public API of pyleecan, one line per name, recorded in ``tests/data/public_api.txt``.

The public API is what the users import from the public modules (their ``__all__``; ``pyleecan.errors``: its
errors): the names, for each class its bases, its own fields and their types, its own public methods and their
parameters, for each function its parameters. ``tests/conventions/test_public_api.py`` compares it with the
recorded one, so that a change of the API is a decision (API policy, ``docs/developer/api_policy.md``).

``python tools/api/public_api.py`` records the API again.
"""

import inspect
import re
import sys
import types
import typing
from importlib import import_module
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
"""Root of the repository"""
RECORD = ROOT / "tests" / "data" / "public_api.txt"
"""File of the recorded API"""

PUBLIC_MODULES = [
    "pyleecan",
    "pyleecan.definitions",
    "pyleecan.electrical",
    "pyleecan.errors",
    "pyleecan.force",
    "pyleecan.geometry",
    "pyleecan.import_data",
    "pyleecan.loss",
    "pyleecan.machine",
    "pyleecan.magnetics",
    "pyleecan.material",
    "pyleecan.mechanics",
    "pyleecan.mesh",
    "pyleecan.model",
    "pyleecan.optimization",
    "pyleecan.output",
    "pyleecan.post",
    "pyleecan.scidatatool",
    "pyleecan.simulation",
    "pyleecan.slot",
    "pyleecan.use_case",
]
"""Modules whose names are public (not the GUI, the interfaces with other tools, ``_core``, ``_vendor``)"""

SIMPLE = (type(None), bool, int, float, complex, str)
"""Types of the defaults written as they are (the others: ``...``)"""


def public_api() -> list[str]:
    """Lines of the public API, sorted.

    Returns
    -------
    lines : list[str]
        One line per module, name, field and method
    """
    lines = []
    for module_name in PUBLIC_MODULES:
        module = import_module(module_name)
        lines.append(module_name)
        for name in public_names(module):
            value = getattr(module, name)
            path = f"{module_name}.{name}"
            if inspect.isclass(value):
                lines += class_lines(path, value)
            elif callable(value):
                lines.append(f"{path}{signature(value)}")
            else:
                lines.append(path)
    return sorted(set(lines))


def public_names(module: types.ModuleType) -> list[str]:
    """Public names of a module.

    Parameters
    ----------
    module : module
        Public module

    Returns
    -------
    names : list[str]
        Its ``__all__``; for ``pyleecan.errors``, its errors
    """
    if module.__name__ == "pyleecan.errors":
        return [
            name
            for name, value in vars(module).items()
            if inspect.isclass(value)
            and issubclass(value, BaseException)
            and not name.startswith("_")
        ]
    return list(module.__all__)


def class_lines(path: str, cls: type) -> list[str]:
    """Lines of a class: its bases, its own fields and its own public methods.

    Parameters
    ----------
    path : str
        Public name of the class (``pyleecan.slot.SlotW11``)
    cls : type
        The class

    Returns
    -------
    lines : list[str]
        Lines of the class
    """
    bases = ", ".join(base.__name__ for base in cls.__bases__ if base is not object)
    lines = [f"{path}({bases})" if bases else path]
    fields = getattr(cls, "model_fields", {})
    for name in vars(cls).get("__annotations__", {}):
        if name in fields:
            lines.append(f"{path}.{name}: {type_name(fields[name].annotation)}")
    for name, value in vars(cls).items():
        if name.startswith("_") or name in fields:
            continue
        if isinstance(value, property):
            lines.append(f"{path}.{name} [property]")
        elif isinstance(value, (staticmethod, classmethod)):
            lines.append(
                f"{path}.{name}{signature(value.__func__)} [{type(value).__name__}]"
            )
        elif inspect.isfunction(value):
            lines.append(f"{path}.{name}{signature(value)}")
    return lines


def signature(function) -> str:
    """Parameters of a function, without their types (``(self, *, lam=None)``).

    Parameters
    ----------
    function : callable
        Function or method

    Returns
    -------
    text : str
        Its parameters
    """
    try:
        parameters = inspect.signature(function).parameters.values()
    except (TypeError, ValueError):  # Builtin without signature
        return "(...)"
    items = []
    star = False
    for parameter in parameters:
        kind = parameter.kind
        if kind is parameter.KEYWORD_ONLY and not star:
            items.append("*")
            star = True
        if kind is parameter.VAR_POSITIONAL:
            items.append(f"*{parameter.name}")
            star = True
        elif kind is parameter.VAR_KEYWORD:
            items.append(f"**{parameter.name}")
        elif parameter.default is parameter.empty:
            items.append(parameter.name)
        else:
            default = parameter.default
            text = repr(default) if isinstance(default, SIMPLE) else "..."
            if isinstance(
                default, str
            ):  # A path of the user folder: the same on every computer
                text = text.replace(user_dir(), "{USER_DIR}")
            items.append(f"{parameter.name}={text}")
        if kind is parameter.POSITIONAL_ONLY:
            items.append("/")  # Merged below
    text = ", ".join(items)
    return "(" + re.sub(r"(, /)+(?=, [^/]|$)", "", text).replace(", /", "") + ")"


def type_name(annotation) -> str:
    """Name of a type, without modules nor metadata (``float | None``, ``list[Slot]``).

    Parameters
    ----------
    annotation : object
        Annotation of a field

    Returns
    -------
    name : str
        Its name
    """
    origin = typing.get_origin(annotation)
    arguments = typing.get_args(annotation)
    if origin is typing.Annotated:
        return type_name(arguments[0])
    if annotation is None or annotation is type(None):
        return "None"
    if origin in (typing.Union, types.UnionType):
        return " | ".join(type_name(item) for item in arguments)
    if origin is typing.Literal:
        return f"Literal[{', '.join(repr(item) for item in arguments)}]"
    if origin is not None:
        name = getattr(origin, "__name__", str(origin))
        return (
            f"{name}[{', '.join(type_name(item) for item in arguments)}]"
            if arguments
            else name
        )
    if isinstance(annotation, type):
        return annotation.__name__
    if annotation is Ellipsis:
        return "..."
    text = str(annotation).replace("typing.", "")
    return re.sub(r"\b(?:\w+\.)+(\w+)", r"\1", re.sub(r" at 0x[0-9a-f]+", "", text))


def user_dir() -> str:
    """Folder of the user, as written in the defaults (``/`` separators).

    Returns
    -------
    path : str
        ``pyleecan.USER_DIR``
    """
    from pyleecan import USER_DIR

    return str(USER_DIR).replace("\\", "/")


def main() -> int:
    """Record the public API in ``tests/data/public_api.txt``.

    Returns
    -------
    status : int
        0
    """
    RECORD.write_text("\n".join(public_api()) + "\n", encoding="utf-8", newline="\n")
    print(f"{RECORD.relative_to(ROOT)}: {len(public_api())} lines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
