"""Handler of FEMM 5.0: the same commands as FEMM 4.2, sent by TCP to a process without window."""

import os
import shutil
import socket
import subprocess
import sys
import time
from threading import Lock
from typing import Any

import numpy as np

from pyleecan._core.check import needed
from pyleecan._core.errors import FEMMError
from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

HOST = "127.0.0.1"
"""Address of FEMM 5.0 (TCP, this computer only)"""
START_DELAY = 30
"""Time to wait for the start of FEMM [s]"""
CLOSE_DELAY = 5
"""Time to wait for the end of FEMM before it is killed [s]"""
ATTEMPTS = 3
"""Starts of FEMM, on another port each time"""
BLOCK_SIZE = 100
"""Number of angles read in one command (air gap flux density)"""
UNIX_FOLDER = "~/.local/opt/femm-qt"
"""Folder of FEMM 5.0 installed for the user (Linux, FreeBSD; tools/femm/build_femm5_linux.sh)"""

_used_ports: set[int] = set()
"""Ports given to the handlers which are open (none twice)"""
_lock = Lock()
"""Lock of _used_ports (handlers opened in threads)"""


class _FEMM5Handler(_FEMMHandler):
    """Object to handle FEMM 5.0: one process and one connection for each object"""

    def __deepcopy__(self, memo=None):
        return _FEMM5Handler()

    def __init__(self, HandleToFEMM=None):
        # No COM: the method of the parent class is not called
        self.HandleToFEMM: Any = HandleToFEMM  # Connection (socket)
        self.file: Any = None
        self.process: subprocess.Popen | None = None
        self.port: int | None = None

    def _send(self, command):
        """Text given by FEMM for a command."""
        sock: Any = needed(self.HandleToFEMM, "HandleToFEMM: FEMM is not open")
        try:
            # Escaped: FEMM reads the command as Python code
            sock.sendall((command.replace("\\", "\\\\") + "\n").encode("utf-8"))
            line = self.file.readline()
        except OSError as error:
            raise FEMMError(f"Connection to FEMM lost: {error}") from error
        if not line:
            raise FEMMError("Connection to FEMM lost")
        text = line.decode("utf-8").rstrip("\r\n")
        if text.startswith("error:"):
            raise FEMMError(text)
        return text

    def _start(self, path):
        """Start the process and connect to it, True if it works."""
        self.port = _free_port()
        self.process = subprocess.Popen(
            [path, "--port", str(self.port)],
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        end = time.monotonic() + START_DELAY
        while time.monotonic() < end and self.process.poll() is None:
            try:
                sock = socket.create_connection((HOST, self.port), timeout=0.2)
            except OSError:
                time.sleep(0.01)
                continue
            sock.settimeout(None)  # A computation can be long
            sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
            self.HandleToFEMM = sock
            self.file = sock.makefile("rb")
            return True
        self.closefemm()
        return False

    def call_array(self, command, size):
        """Array (n, size) of the numbers given by a command (the whole mesh in one call)."""
        values = self._send(command).split("\t")
        return np.array(values, dtype=float).reshape(-1, size)

    def callfemm(self, myString):
        """Send a command, and return its values."""
        text = self._send(myString)
        values = [_read_value(x.strip()) for x in text.split("\t") if x.strip()]
        return values[0] if len(values) == 1 else values

    def callfemm_noeval(self, myString):
        """Send a command, without its values."""
        self._send(myString)

    def closefemm(self):
        """Close the connection: FEMM ends with it."""
        if self.file is not None:
            self.file.close()
        if self.HandleToFEMM is not None:
            self.HandleToFEMM.close()
        self.file = self.HandleToFEMM = None
        if self.process is not None:
            try:
                self.process.wait(CLOSE_DELAY)
            except subprocess.TimeoutExpired:
                self.process.kill()
                self.process.wait()
            self.process = None
        if self.port is not None:
            _used_ports.discard(self.port)
            self.port = None

    def copy(self):
        """New handler, not connected to FEMM"""
        return _FEMM5Handler()

    def doargs(self, *arg):
        """Text of the arguments of a command (None and False: 0, as for FEMM 4.2)"""
        return super().doargs(*(0 if x is None or x is False else x for x in arg))

    def mi_readdxf2(self, docname, tol):
        """Read a DXF file with a tolerance (the errors are not printed)."""
        self.callfemm(f"mi_readdxf({self.quote(docname)}, {tol})")

    def mi_savedxf2(self, docname, tol):
        """Save a DXF file with a tolerance (the errors are not printed)."""
        self.callfemm(f"mi_savedxf({self.quote(docname)}, {tol})")

    def num(self, n):
        """Text of a number (None and False: 0, as for FEMM 4.2)"""
        return super().num(0 if n is None or n is False else n)

    def openfemm(self, *arg, femmpath=""):
        """Start FEMM: openfemm(1) without window, openfemm() with its window."""
        if self.HandleToFEMM is not None:
            raise FEMMError("An instance FEMM is already open")
        path = femmpath or find_femm5(is_window=not arg or arg[0] == 0)
        if not path:
            raise FEMMError(
                "FEMM 5.0 is not found: install it, or set the environment variable "
                "FEMM_DIR to the folder of femm_headless"
            )
        if not any(self._start(path) for _ in range(ATTEMPTS)):
            raise FEMMError(f"FEMM 5.0 does not start: {path}")
        self.callfemm(
            "setcurrentdirectory(" + self.quote(self.fixpath(os.getcwd())) + ")"
        )

    def read_airgap_flux(self, name, degrees, base):
        """Flux density Br, Bt (n, 2) of an air gap element at some angles [deg]."""
        blocks = []
        for start in range(0, len(degrees), BLOCK_SIZE):
            angles = ",".join(
                repr(float(angle)) for angle in degrees[start : start + BLOCK_SIZE]
            )
            command = (
                f"tuple([v for a in ({angles},) "
                f"for v in mo_getgapb({self.quote(name)},a)])"
            )
            blocks.append(self.call_array(command, 2))
        return np.concatenate(blocks)

    def read_mesh_solution(self, base):
        """Nodes (x, y, A), elements (3 nodes, center, area, group), results (B, H, mu, A)."""
        self.mo_smooth("off")
        elements = self.call_array("mo_getallelements()", 7)
        nodes = self.call_array(
            "tuple([v for k in range(1,int(mo_numnodes())+1) for p in (mo_getnode(k),)"
            " for v in (p[0],p[1],mo_getpointvalues(p[0],p[1])[0])])",
            3,
        )
        results = self.call_array(
            "tuple([p[i] for k in range(1,int(mo_numelements())+1)"
            " for e in (mo_getelement(k),) for p in (mo_getpointvalues(e[3],e[4]),)"
            " for i in (1,2,5,6,9,0)])",
            6,
        )
        return nodes, elements, results


def find_femm5(is_window: bool = False) -> str | None:
    """Path of the program of FEMM 5.0 (with its window or not), None if it is not installed."""
    is_windows_os = sys.platform == "win32"
    if is_window:
        names = ["femm_gui"]
    elif is_windows_os:
        names = ["femm_headlessw", "femm_headless"]  # "w": no console
    else:
        names = ["femm_headless"]
    # Folders of the binding of FEMM (FEMM_DIR is set by its installer)
    folders = [os.environ.get("FEMM_DIR", "")]
    if is_windows_os:
        folders.append("c:/femm-qt/bin")
    else:
        # Installers of FEMM and tools/femm/build_femm5_linux.sh
        folders.append(os.path.expanduser(UNIX_FOLDER))
    for folder in ("/Applications", os.path.expanduser("~/Applications")):
        folders.append(folder + "/femm_gui.app/Contents/MacOS")
    for name in names:
        file_name = name + ".exe" if is_windows_os else name
        for folder in folders:
            path = os.path.join(folder, file_name)
            if folder and os.path.isfile(path):
                return path
        path = shutil.which(name)
        if path:
            return path
    return None


def _free_port():
    """Port which is not used, nor given to another handler."""
    with _lock:
        while True:
            with socket.socket() as sock:
                sock.bind((HOST, 0))
                port = sock.getsockname()[1]
            if port not in _used_ports:
                _used_ports.add(port)
                return port


def _read_value(text):
    """Value of a text given by FEMM: integer, float, complex number or text."""
    for convert in (int, float):
        try:
            return convert(text)
        except ValueError:
            pass
    try:
        return complex(text.strip("()").replace("*I", "j").replace("I", "j"))
    except ValueError:
        return text
