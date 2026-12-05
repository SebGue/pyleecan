"""Handler of FEMM 4.2 (COM, pyfemm): commands, answers, saved with the results."""

from unittest import mock

import numpy as np
import pytest

from pyleecan._core.class_lookup import import_class
from pyleecan._core.errors import FEMMError
from pyleecan._core.io.load import load
from pyleecan.interfaces.femm import femm_handler
from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

OPENFEMM_42 = _FEMMHandler.openfemm
"""Method of the class, before the fixture which forbids starting FEMM (tests/conftest.py)"""


def test_femm42_windows_only(monkeypatch):
    """FEMM 4.2 (COM) outside Windows: an error giving FEMM 5.0 (FEMM is not started)."""
    monkeypatch.setattr(femm_handler, "is_windows_os", False)
    monkeypatch.setattr(_FEMMHandler, "openfemm", OPENFEMM_42)
    with pytest.raises(FEMMError, match="FEMM 4.2 runs on Windows only"):
        _FEMMHandler().openfemm(1)


def test_pyfemm_commands():
    """The commands of pyfemm (official) send through the connection of each handler."""
    first = _FEMMHandler(HandleToFEMM=mock.Mock())
    second = _FEMMHandler(HandleToFEMM=mock.Mock())
    for handler in (first, second):
        handler.HandleToFEMM.mlab2femm.return_value = "[ 0.1 1.5 2 ]"
    first.mi_addnode(1, 2.5)
    first.mi_addcircprop("A", 1 + 2j, 1)
    assert second.mo_getb(0, 0.5) == [1.5, 2]
    sent = [call.args[0] for call in first.HandleToFEMM.mlab2femm.call_args_list]
    assert sent == ["mi_addnode(1,2.5)", 'mi_addcircprop("A",(1+2*I),1)']
    second.HandleToFEMM.mlab2femm.assert_called_once_with("mo_getpointvalues(0,0.5)")
    assert first.AWG(10) == pytest.approx(8.2514694 * np.exp(-1.15943))
    with pytest.raises(AttributeError, match="no attribute 'mi_nothing'"):
        first.mi_nothing()


def test_femm_noeval():
    """The command is sent to FEMM 4.2 (COM), its answer is not read (TypeError in v1)."""
    handler = femm_handler._FEMMHandler(HandleToFEMM=mock.Mock())
    handler.HandleToFEMM.mlab2femm.return_value = "error: not read"
    handler.callfemm_noeval("quit()")
    handler.HandleToFEMM.mlab2femm.assert_called_once_with("quit()")


@pytest.mark.parametrize(
    "text, expected",
    [
        ("", []),
        ("[ 1.5 -2 ]", [1.5, -2]),
        ("[ 3 ]", 3),
        ("[ 1e-3 ]", 1e-3),
        ("[ 1+I*2 3 ]", [1 + 2j, 3]),
        ("[]", []),
    ],
)
def test_read_result_femm(text, expected):
    result = femm_handler._read_result(text)
    assert result == expected and type(result) is type(expected)


def test_read_error_femm():
    with pytest.raises(Exception, match="error: no document 1"):
        femm_handler._read_result("error: no document 1")


def test_femm_handlers_equal():
    """The handlers saved with the results hold no value."""
    from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

    assert _FEMMHandler() == _FEMMHandler()
    assert _FEMMHandler() != 1


def test_femm_handler_dump_is_loaded():
    from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

    assert import_class("_FEMMHandler") is _FEMMHandler
    OutMagFEMM = import_class("OutMagFEMM")
    dump = {"__class__": "_FEMMHandler", "HandleToFEMM": None}
    out = load({"__class__": "OutMagFEMM", "handler_list": [dump]})
    assert isinstance(out.handler_list[0], _FEMMHandler)  # Loaded (both backends)
