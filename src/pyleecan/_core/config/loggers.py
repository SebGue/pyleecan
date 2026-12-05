"""Default loggers: console, and log file of the user."""

from logging import CRITICAL, DEBUG, INFO
from logging.handlers import RotatingFileHandler
from logging.config import dictConfig
from os import makedirs
from os.path import dirname

from pyleecan._core.config.paths import USER_DIR

# Default level in every loggers
DEFAULT_LOG_NAME = "Pyleecan"
"""Name of the main logger of pyleecan (parent of the others)"""
GUI_LOG_NAME = DEFAULT_LOG_NAME + ".GUI"
"""Name of the logger of the GUI"""
SUB_LOG_LIST = ["Machine", "Electrical", "Magnetics", "Force", "Mechanics", "Loss"]
"""Loggers of the modules, children of the main logger (Pyleecan.Machine...)"""

CONSOLE_LEVEL = INFO
"""Lowest level of the messages printed in the console"""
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


def gen_logger_config_dict(logger_name):
    """Configuration of a logger: console (INFO) and file of the user (DEBUG)."""
    log_config_dict = {
        "version": 1,
        # Define loggers
        "loggers": {
            logger_name: {  # Default logger
                "level": "DEBUG",
                "propagate": False,
                "handlers": [
                    "console_handler",
                    "file_handler",
                ],  # Different handler enable to use differents formats, and to handle different stream (stdout, stderr,...)
            },
        },
        # Handlers definition
        "handlers": {
            "console_handler": {
                "level": CONSOLE_LEVEL,
                "formatter": "console_formatter",
                "class": "logging.StreamHandler",
                "stream": "ext://sys.stdout",
            },
            "file_handler": {  # <------- FileHandler
                "level": FILE_LEVEL,
                "formatter": "file_formatter",
                "class": "pyleecan._core.config.loggers.UserFileHandler",
                "filename": USER_DIR + "/" + LOG_FILE_NAME,
                "mode": "a",
                "maxBytes": LOG_MAX_BYTES,
                "backupCount": 1,  # pyleecan.log.1: at most twice LOG_MAX_BYTES
                "delay": True,  # Opened by the first message
            },
        },
        # Define formatters
        "formatters": {
            "console_formatter": {
                "format": CONSOLE_FORMAT,
                "datefmt": CONSOLE_DATE_FORMAT,
            },
            "file_formatter": {"format": FILE_FORMAT, "datefmt": FILE_DATE_FORMAT},
        },
        "disable_existing_loggers": False,
    }

    for log in SUB_LOG_LIST:
        log_config_dict["loggers"][logger_name + "." + log] = {
            "level": "DEBUG",
            "propagate": True,
            "handlers": [],
        }
    return log_config_dict


def init_default_log():
    """Configuration of the loggers when pyleecan is imported."""
    # Init default loggers
    log_dict = gen_logger_config_dict(DEFAULT_LOG_NAME)
    log_dict["loggers"][""] = {"level": "NOTSET", "handlers": []}  # root logger
    log_dict["loggers"][GUI_LOG_NAME] = {
        "level": "DEBUG",
        "propagate": True,
        "handlers": [],
    }
    dictConfig(log_dict)
