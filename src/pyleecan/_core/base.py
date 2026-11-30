"""Marker base of the Pyleecan class bases."""


class PyleecanBase:
    """Marker base of every Pyleecan class base.

    It has no state and no behaviour: it lets the shared support code recognize the
    Pyleecan classes without importing an implementation.
    """

    __slots__ = ()


def is_pyleecan_class(value):
    """True if value is a Pyleecan class (not one of the bases).

    Parameters
    ----------
    value : object
        Object to check

    Returns
    -------
    is_class : bool
        True for a Pyleecan class
    """
    return (
        isinstance(value, type)
        and issubclass(value, PyleecanBase)
        and not value.__module__.startswith("pyleecan._core.")
    )
