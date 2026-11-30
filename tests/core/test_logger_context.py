"""Loggers without the parent chain (PLAN.md Step 9)."""


from pyleecan.classes_common.logger_context import get_logger, logger_context
from pyleecan.loggers import DEFAULT_LOG_NAME


class Obj:
    def __init__(self, logger_name=None, parent=None):
        if logger_name is not None:
            self.logger_name = logger_name
        self.parent = parent


def test_get_logger_order():
    """Own logger_name, then the simulation in progress, then parents, then default."""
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
    # Legacy layer: the parents, out of a simulation
    assert get_logger(Obj(parent=Obj(parent=Obj("Pyleecan.Machine")))).name == "Pyleecan.Machine"
