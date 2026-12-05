"""Handler of FEMM 5.0 (TCP): answers, errors, commands, program found and started."""

import copy
import socket
from threading import Thread

import numpy as np
import pytest

from pyleecan._core.errors import FEMMError
from pyleecan.interfaces.femm import femm5_handler
from pyleecan.interfaces.femm.femm5_handler import _FEMM5Handler, find_femm5
from pyleecan.interfaces.femm.femm_handler import _FEMMHandler


class Server:
    """Program which gives the answers of FEMM 5.0, and keeps the commands."""

    def __init__(self, answers):
        self.answers, self.commands = answers, []
        self.socket = socket.create_server(("127.0.0.1", 0))
        self.port = self.socket.getsockname()[1]
        self.thread = Thread(target=self.run, daemon=True)
        self.thread.start()

    def run(self):
        connection, _ = self.socket.accept()
        with connection, connection.makefile("rb") as file:
            for line in file:
                command = line.decode().rstrip("\n")
                self.commands.append(command)
                if command == "stop()":
                    return
                connection.sendall((self.answers.get(command, "") + "\n").encode())

    def handler(self):
        """Handler connected to the program."""
        handler = _FEMM5Handler()
        handler.HandleToFEMM = socket.create_connection(("127.0.0.1", self.port))
        handler.file = handler.HandleToFEMM.makefile("rb")
        return handler


@pytest.fixture
def femm():
    """{command: answer} -> handler, commands sent."""
    opened = []

    def connect(answers):
        server = Server(answers)
        handler = server.handler()
        opened.append((server, handler))
        return handler, server.commands

    yield connect
    for server, handler in opened:
        handler.closefemm()
        server.thread.join(5)
        server.socket.close()


@pytest.mark.parametrize(
    "answer, expected",
    [
        ("", []),
        ("3", 3),
        ("1.5\t-2", [1.5, -2]),
        ("(1+2j)\t0", [1 + 2j, 0]),
        ("1-2*I", 1 - 2j),
        ("text", "text"),
    ],
)
def test_values(femm, answer, expected):
    handler, _ = femm({"f()": answer})
    assert handler.callfemm("f()") == expected


def test_errors(femm):
    handler, _ = femm({"f()": "error:no document"})
    with pytest.raises(FEMMError, match="no document"):
        handler.callfemm("f()")
    handler.closefemm()
    with pytest.raises(FEMMError, match="FEMM is not open"):
        handler.callfemm("f()")


def test_connection_lost():
    server = Server({})
    handler = server.handler()
    with pytest.raises(FEMMError, match="lost"):
        handler.callfemm("stop()")
    handler.closefemm()
    server.socket.close()


def test_commands(femm):
    """Paths, None and False of the commands."""
    handler, commands = femm({})
    handler.mi_saveas(r"C:\new\a.fem")
    handler.mi_setsegmentprop("bc", None, None, False, None)
    handler.mi_setblockprop("Air", False, np.float64(0.5), "<None>", 0, 1, None)
    handler.mi_readdxf2("a.dxf", 0.1)
    assert r"\n" not in commands[0].replace(r"\\n", "")
    assert commands[1] == 'mi_setsegmentprop("bc",0,0,0,0)'
    assert commands[2] == 'mi_setblockprop("Air",0,0.5,"<None>",0,1,0)'
    assert commands[3] == 'mi_readdxf("a.dxf", 0.1)'


def test_mesh_solution(femm):
    handler, commands = femm({"mo_getallelements()": "1\t2\t3\t0.5\t0.5\t1e-3\t10"})
    array = handler.call_array("mo_getallelements()", 7)
    assert array.tolist() == [[1, 2, 3, 0.5, 0.5, 1e-3, 10]]


def test_copy():
    handler = _FEMM5Handler()
    assert type(handler.copy()) is type(copy.deepcopy(handler)) is _FEMM5Handler
    assert handler == _FEMMHandler()  # No value
    assert _FEMMHandler.model_validate(handler.model_dump()) == handler


@pytest.mark.parametrize("is_window", [False, True])
def test_no_window(monkeypatch, tmp_path, is_window):
    """openfemm(1): the program without window."""
    suffix = ".exe" if femm5_handler.sys.platform == "win32" else ""
    for name in ("femm_gui", "femm_headless"):
        (tmp_path / (name + suffix)).touch()
    monkeypatch.setenv("FEMM_DIR", str(tmp_path))
    names = ("femm_gui",) if is_window else ("femm_headless", "femm_headlessw")
    path = find_femm5(is_window=is_window)
    assert path is not None
    assert femm5_handler.os.path.basename(path).removesuffix(".exe") in names


def test_user_folder_linux(monkeypatch, tmp_path):
    """Linux: FEMM 5.0 found in ~/.local/opt/femm-qt without FEMM_DIR nor PATH."""
    folder = tmp_path / ".local" / "opt" / "femm-qt"
    folder.mkdir(parents=True)
    (folder / "femm_headless").touch()
    monkeypatch.setattr(femm5_handler.sys, "platform", "linux")
    monkeypatch.delenv("FEMM_DIR", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))  # expanduser on Windows
    monkeypatch.setattr(femm5_handler.shutil, "which", lambda name: None)
    path = find_femm5()
    assert path is not None
    assert femm5_handler.os.path.samefile(path, folder / "femm_headless")


@pytest.mark.femm
@pytest.mark.skipif(find_femm5() is None, reason="FEMM 5.0 is needed")
def test_open_close():
    """Two programs at the same time, stopped with their handlers."""
    opened = [_FEMM5Handler(), _FEMM5Handler()]
    processes = []
    for handler in opened:
        handler.openfemm(1)
        processes.append(handler.process)
        handler.newdocument(0)
        assert "headless" in handler.process.args[0]
    assert opened[0].port != opened[1].port
    for handler in opened:
        handler.closefemm()
    assert all(process.poll() is not None for process in processes)
