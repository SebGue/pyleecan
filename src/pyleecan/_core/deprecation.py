"""Deprecation of the public API: the old name works and warns for at least one minor version (API policy).

``@deprecated("2.1", use="new_name")`` on a function or method, ``warn_deprecated`` for the other cases (an argument,
a value). The warning is a ``DeprecationWarning``, shown by Python in ``__main__``, the notebooks and the tests.
"""

import functools
import warnings
from collections.abc import Callable
from typing import ParamSpec, TypeVar

P = ParamSpec("P")
"""Parameters of the function deprecated"""
R = TypeVar("R")
"""Result of the function deprecated"""


def deprecated(
    since: str, *, use: str | None = None, removed_in: str | None = None
) -> Callable[[Callable[P, R]], Callable[P, R]]:
    """Decorator of a function or method deprecated: it warns each time it is called.

    Parameters
    ----------
    since : str
        Version deprecating it (``"2.1"``)
    use : str, optional
        What to use instead (``"Slot.comp_height"``)
    removed_in : str, optional
        Version removing it; at least the next minor version after ``since``

    Returns
    -------
    decorator : callable
        Decorator of the function
    """

    def decorator(function: Callable[P, R]) -> Callable[P, R]:
        name = getattr(function, "__qualname__", repr(function))  # Any callable

        @functools.wraps(function)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> R:
            warn_deprecated(
                name,
                since,
                use=use,
                removed_in=removed_in,
                stacklevel=3,
            )
            return function(*args, **kwargs)

        return wrapper

    return decorator


def deprecation_message(
    name: str, since: str, *, use: str | None = None, removed_in: str | None = None
) -> str:
    """Message of a deprecation.

    Parameters
    ----------
    name : str
        Name deprecated
    since : str
        Version deprecating it
    use : str, optional
        What to use instead
    removed_in : str, optional
        Version removing it

    Returns
    -------
    message : str
        ``"f is deprecated since pyleecan 2.1 and will be removed in 2.3: use g"``
    """
    removal = f"in {removed_in}" if removed_in else "in a later version"
    message = (
        f"{name} is deprecated since pyleecan {since} and will be removed {removal}"
    )
    return f"{message}: use {use}" if use else message


def warn_deprecated(
    name: str,
    since: str,
    *,
    use: str | None = None,
    removed_in: str | None = None,
    stacklevel: int = 2,
) -> None:
    """Warn that a name (function, argument, value) is deprecated.

    Parameters
    ----------
    name : str
        Name deprecated
    since : str
        Version deprecating it
    use : str, optional
        What to use instead
    removed_in : str, optional
        Version removing it
    stacklevel : int
        Level of the caller the warning points to (2: the caller of the function warning)
    """
    message = deprecation_message(name, since, use=use, removed_in=removed_in)
    warnings.warn(message, DeprecationWarning, stacklevel=stacklevel)
