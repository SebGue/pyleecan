"""Logger of the pyleecan objects.

``Simulation.init_logger`` gives logger names to the simulation, its models and its
output (with a log file per simulation). The logger of an object is:

1. its own ``logger_name``;
2. else the one of the simulation being run: ``Simulation.run`` sets the logger context
   (``logger_context(simulation)``), the name is read when the logger is requested,
   nested simulations get their own context;
3. else the default logger.
"""

from contextlib import contextmanager
from contextvars import ContextVar
from logging import Logger, getLogger

from pyleecan._core.config.loggers import DEFAULT_LOG_NAME

_CONTEXT = ContextVar("pyleecan_logger_context", default=None)
"""Object giving the logger name of the simulation in progress"""


def _logger_name(obj):
    name = getattr(obj, "logger_name", None)
    return name if name not in (None, "") else None


def get_logger(obj=None) -> Logger:
    """Get the logger of a pyleecan object.

    Parameters
    ----------
    obj : object, optional
        A pyleecan object (None: the logger of the simulation in progress)

    Returns
    -------
    logger : logging.Logger
        Logger of the object, of the simulation in progress or the default one
    """
    name = _logger_name(obj)
    if name is None:  # The simulation in progress
        context = _CONTEXT.get()
        if context is not None:
            name = _logger_name(context)
    return getLogger(name if name is not None else DEFAULT_LOG_NAME)


@contextmanager
def logger_context(obj):
    """Use the logger of obj for the objects without logger in the block.

    Parameters
    ----------
    obj : object
        Object with a logger_name (a Simulation), read when a logger is
        requested
    """
    token = _CONTEXT.set(obj)
    try:
        yield obj
    finally:
        _CONTEXT.reset(token)
