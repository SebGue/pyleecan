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
