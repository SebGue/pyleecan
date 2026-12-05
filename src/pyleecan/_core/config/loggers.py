"""Loggers of pyleecan: console, and log file of the user.

Pyleecan sets up its own loggers only (``Pyleecan``, and the logger of each simulation), never the root logger nor
the handlers of the application: no ``logging.config.dictConfig``, which closes every handler of the process. The
messages go to the log file, and to the console while the application has not configured logging; once it has (a
handler on the root logger: ``logging.basicConfig``, pytest...), they go to its handlers instead, at the level of its
root logger.
"""

import sys
from logging import (
    CRITICAL,
    DEBUG,
    INFO,
    Formatter,
    Handler,
    Logger,
    LogRecord,
    StreamHandler,
    getLogger,
)
from logging.handlers import RotatingFileHandler
from os import makedirs
from os.path import dirname

from pyleecan._core.config.paths import USER_DIR

DEFAULT_LOG_NAME = "Pyleecan"
"""Name of the main logger of pyleecan (parent of the others)"""
GUI_LOG_NAME = DEFAULT_LOG_NAME + ".GUI"
"""Name of the logger of the GUI"""

CONSOLE_LEVEL = INFO
"""Lowest level of the messages printed in the console (or given to the handlers of the application)"""
CONSOLE_FORMAT = "[%(asctime)s] %(message)s"
"""Format of the messages printed in the console"""
CONSOLE_DATE_FORMAT = "%H:%M:%S"
"""Format of the time of the messages printed in the console"""

FILE_LEVEL = DEBUG
"""Lowest level of the messages written in the log file of the user"""
FILE_FORMAT = "%(asctime)s-%(levelname)7s: %(message)s [%(name)s]"
"""Format of the messages written in the log file"""
FILE_DATE_FORMAT = "%Y-%m-%d %H:%M:%S"
"""Format of the date of the messages written in the log file"""
LOG_FILE_NAME = "pyleecan.log"
"""Log file in the folder of the user"""
LOG_MAX_BYTES = 10 * 1024**2
"""Size of the log file [B] beyond which it becomes pyleecan.log.1 (the previous one deleted) and a new one starts"""


class ConsoleHandler(StreamHandler):
    """Console of pyleecan (the current ``sys.stdout``), or the handlers of the application when it has some.

    The logger of pyleecan does not propagate: without handler on the root logger, the messages are printed; with
    some, they are given to the root logger (its level and filters), so the application sees them once, and not the
    debug messages of the log file.
    """

    def __init__(self, level: int = CONSOLE_LEVEL):
        super().__init__()
        self.setLevel(level)
        self.setFormatter(Formatter(CONSOLE_FORMAT, CONSOLE_DATE_FORMAT))

    @property
    def stream(self):
        """Current standard output (replaced by notebooks and tests)."""
        return sys.stdout

    @stream.setter
    def stream(self, value):
        pass  # Always the current sys.stdout

    def emit(self, record: LogRecord) -> None:
        """Print the record, or give it to the root logger of the application."""
        root = getLogger()
        if root.handlers:
            if record.levelno >= root.getEffectiveLevel():
                root.handle(record)
        else:
            super().emit(record)


class UserFileHandler(RotatingFileHandler):
    """Log file whose folder is created by the first message, limited in size (``LOG_MAX_BYTES``).

    Without access to the folder, the messages only go to the console.
    """

    def _open(self):
        makedirs(dirname(self.baseFilename), exist_ok=True)
        return super()._open()

    def emit(self, record):
        """Write a record; a file which can't be written is not used any more."""
        try:
            super().emit(record)
        except OSError:
            self.setLevel(CRITICAL + 1)


def get_log_file(logger: Logger) -> str:
    """Log file of a logger set up by pyleecan.

    Parameters
    ----------
    logger : Logger
        Logger of pyleecan or of a simulation

    Returns
    -------
    path : str
        Path of its log file; "" if it has none
    """
    for handler in logger.handlers:
        if isinstance(handler, UserFileHandler):
            return handler.baseFilename
    return ""


def init_default_log() -> None:
    """Set up the logger of pyleecan when it is imported: console and log file in the folder of the user."""
    set_logger(DEFAULT_LOG_NAME, USER_DIR + "/" + LOG_FILE_NAME)


def set_console_level(logger: Logger, level: int) -> None:
    """Lowest level of the messages of a logger printed in the console (WARNING for the nested simulations).

    Parameters
    ----------
    logger : Logger
        Logger set up by pyleecan
    level : int
        Level of the console handler
    """
    for handler in logger.handlers:
        if isinstance(handler, ConsoleHandler):
            handler.setLevel(level)


def set_logger(name: str, log_path: str) -> Logger:
    """Set up a logger of pyleecan: console and log file, in place of the ones it had (closed).

    Parameters
    ----------
    name : str
        Name of the logger (its children, ``<name>.Machine``..., use its handlers)
    log_path : str
        Log file

    Returns
    -------
    logger : Logger
        The logger
    """
    logger = getLogger(name)
    for handler in list(logger.handlers):
        if isinstance(handler, _HANDLERS):
            logger.removeHandler(handler)
            handler.close()
    logger.setLevel(DEBUG)
    logger.propagate = (
        False  # The console handler gives the messages to the application
    )
    logger.addHandler(ConsoleHandler())
    file_handler = UserFileHandler(
        log_path,
        maxBytes=LOG_MAX_BYTES,
        backupCount=1,  # pyleecan.log.1: at most twice LOG_MAX_BYTES (without it, no rollover)
        delay=True,  # Opened by the first message
    )
    file_handler.setLevel(FILE_LEVEL)
    file_handler.setFormatter(Formatter(FILE_FORMAT, FILE_DATE_FORMAT))
    logger.addHandler(file_handler)
    return logger


_HANDLERS: tuple[type[Handler], ...] = (ConsoleHandler, UserFileHandler)
"""Handlers set by pyleecan, replaced when a logger is set up again"""
