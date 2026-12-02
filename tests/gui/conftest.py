"""Configuration of the tests of the GUI."""

import sys

import pytest


@pytest.fixture(autouse=True, scope="module")
def delete_windows():
    """The windows of a module are not kept in memory (1.5 GB for all of them)."""
    yield
    if "PySide6.QtWidgets" not in sys.modules:
        return
    from PySide6.QtCore import QCoreApplication, QEvent
    from PySide6.QtWidgets import QApplication

    if not isinstance(QApplication.instance(), QApplication):
        return
    for window in QApplication.topLevelWidgets():
        window.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def pytest_sessionfinish(session):
    """Qt objects freed while Python runs, not during its shutdown.

    Python 3.11 on Linux aborted at its exit after the GUI FEMM tests (bool_dealloc: a reference to
    True or False released once too often by a C extension); freed here, an error has a stack.
    """
    if "PySide6.QtWidgets" not in sys.modules:
        return
    import gc

    import shiboken6
    from PySide6.QtCore import QCoreApplication, QEvent
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance()
    if app is None:
        return
    for window in QApplication.topLevelWidgets():
        window.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    gc.collect()
    shiboken6.delete(app)
    gc.collect()
