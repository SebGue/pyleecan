"""Loggers of the objects."""


from pyleecan._core.logger_context import get_logger, logger_context
from pyleecan._core.config.loggers import DEFAULT_LOG_NAME


class Obj:
    def __init__(self, logger_name=None):
        if logger_name is not None:
            self.logger_name = logger_name


def test_get_logger_order():
    """Own logger_name, then the simulation in progress, then default."""
    assert get_logger(Obj("Pyleecan.Own")).name == "Pyleecan.Own"
    assert get_logger(Obj()).name == DEFAULT_LOG_NAME
    assert get_logger(None).name == DEFAULT_LOG_NAME
    simu = Obj()
    with logger_context(simu):
        simu.logger_name = "Pyleecan.Simu"  # Set after the context (init_logger)
        assert get_logger(Obj()).name == "Pyleecan.Simu"
        assert get_logger(Obj("Pyleecan.Own")).name == "Pyleecan.Own"
        with logger_context(Obj("Pyleecan.Sub")):  # Nested simulation
            assert get_logger(Obj()).name == "Pyleecan.Sub"
        assert get_logger(Obj()).name == "Pyleecan.Simu"
