"""Handler of FEMM 4.2 (COM, Windows): the commands are the functions of pyfemm (official)."""

import os
from collections.abc import Callable
from math import exp
from types import FunctionType
from typing import Any

import femm as pyfemm
import numpy as np

if hasattr(pyfemm, "FemmSession"):  # Python binding of FEMM 5.0: also named femm
    raise ImportError(
        "The module femm is the binding of FEMM 5.0 (pyfemm-qt): pyleecan needs pyfemm, the one "
        "of FEMM 4.2 (pip install pyfemm), and talks to FEMM 5.0 itself"
    )

try:
    import pythoncom  # ty: ignore[unresolved-import]  (Windows)
    import win32com.client  # ty: ignore[unresolved-import]  (Windows)

    is_windows_os = True
    """True if the COM interface of FEMM 4.2 is available (Windows)"""
except ImportError:
    is_windows_os = False

from pyleecan._core.check import needed
from pyleecan._core.errors import FEMMError


class _FEMMHandler(object):
    """
    Object to handle FEMM
    enable to start FEMM and run commands in it
    """

    __hash__ = None

    def __deepcopy__(self, memo=None):
        return _FEMMHandler()

    def __eq__(self, other):
        # The connection to FEMM is not a value: it is neither saved nor copied
        return isinstance(other, _FEMMHandler)

    def __getattr__(self, name: str) -> Callable[..., Any]:
        """Command of FEMM not defined here: the function of pyfemm (official), sending through
        this handler"""
        if name.startswith("__"):
            raise AttributeError(name)
        try:
            return self._pyfemm()[name]
        except KeyError:
            raise AttributeError(
                f"{type(self).__name__} has no attribute {name!r} (nor pyfemm)"
            ) from None

    def __init__(self, HandleToFEMM=None):
        self.HandleToFEMM = HandleToFEMM
        if is_windows_os:
            pythoncom.CoInitialize()

    def _pyfemm(self) -> dict[str, Callable[..., Any]]:
        """Functions of pyfemm sending through this handler (made once)"""
        commands = self.__dict__.get("_commands")
        if commands is None:
            commands = self.__dict__["_commands"] = _bind_pyfemm(self)
        return commands

    def _run_lua(self, name, **values):
        """Run a Lua script of this folder, its words being replaced by the values."""
        with open(os.path.join(os.path.dirname(__file__), name)) as file:
            script = file.read()
        for word, value in values.items():
            script = script.replace(word, str(value))
        path = values["my_path"] + ".lua"
        with open(path, "w") as file:
            file.write(script)
        self.callfemm(f'dofile("{path}")')
        os.remove(path)

    def callfemm(self, myString):
        """Send a command, and return its values."""
        HandleToFEMM: Any = needed(self.HandleToFEMM, "HandleToFEMM: FEMM is not open")
        return _read_result(HandleToFEMM.mlab2femm(myString))

    def callfemm_noeval(self, myString):
        """Send a command, without its values."""
        HandleToFEMM: Any = needed(self.HandleToFEMM, "HandleToFEMM: FEMM is not open")
        HandleToFEMM.mlab2femm(myString)

    def closefemm(self):
        """No reference to the COM object: FEMM 4.2 closes."""
        self.HandleToFEMM = None

    def copy(self):
        return _FEMMHandler()

    def doargs(self, *arg):
        """Text of the arguments of a command (pyfemm)"""
        return self._pyfemm()["doargs"](*arg)

    def mi_readdxf2(self, docname, tol):
        self.callfemm(
            "print(mi_readdxf(" + self.quote(docname) + ", " + str(tol) + "))"
        )

    def mi_savedxf2(self, docname, tol):
        self.callfemm(
            "print(mi_savedxf(" + self.quote(docname) + ", " + str(tol) + "))"
        )

    def model_dump(self, **kwargs):
        """Saved data: the connection to FEMM is not saved"""
        return {"__class__": "_FEMMHandler"}

    @classmethod
    def model_validate(cls, data, **kwargs):
        """Handler of saved data: not connected to FEMM"""
        return cls()

    def num(self, n):
        """Text of a number for FEMM (pyfemm)"""
        return self._pyfemm()["num"](n)

    def openfemm(self, *arg):
        """Start FEMM 4.2 (Windows, COM): openfemm(1) without window, openfemm() with it.

        FEMM 4.2 runs on Windows only; FEMM 5.0 runs on Linux and macOS (handlers.py).
        """
        if not is_windows_os:
            raise FEMMError(
                "FEMM 4.2 runs on Windows only: install FEMM 5.0 "
                "(Linux: tools/femm/build_femm5_linux.sh), or set PYLEECAN_FEMM=5.0"
            )
        if self.HandleToFEMM is not None:
            raise FEMMError("An instance FEMM is already open")
        self.HandleToFEMM = win32com.client.Dispatch("femm.ActiveFEMM")
        self.callfemm(
            "setcurrentdirectory(" + self.quote(self.fixpath(os.getcwd())) + ")"
        )
        if len(arg) == 0 or arg[0] == 0:
            self.main_restore()

    def read_airgap_flux(self, name, degrees, base):
        """Flux density Br, Bt (n, 2) of an air gap element at some angles [deg].

        A Lua script reads all the points (files named after base): one call to FEMM.
        """
        base = base.replace("\\", "/")
        path_angle, path_flux = base + "_angle.txt", base + "_flux.txt"
        np.savetxt(path_angle, degrees, fmt="%.17g")
        self._run_lua(
            "get_airgap_flux_femm.lua",
            my_path=base,
            my_number=len(degrees),
            my_name=name,
        )
        values = np.loadtxt(path_flux, ndmin=2)
        os.remove(path_angle)
        os.remove(path_flux)
        return values

    def read_mesh_solution(self, base):
        """Nodes (x, y, A), elements (3 nodes, center, area, group), results (B, H, mu, A).

        A Lua script writes them in files named after base.
        """
        base = base.replace("\\", "/")
        self._run_lua("get_mesh_data_femm.lua", my_path=base)
        arrays = []
        for name in ("nodes", "elements", "results"):
            path = f"{base}_{name}.txt"
            arrays.append(np.loadtxt(path, delimiter=" ", ndmin=2))
            os.remove(path)
        return tuple(arrays)


def _read_result(text):
    """Values of the text given by FEMM for a command: "[ 1.5 2 ]", "error: ..." or ""."""
    if not text:
        return []
    if text[0] == "e":
        raise Exception(text)
    values = _read_numbers(text)
    if values is None:  # Complex numbers, texts, matrices
        values = eval(
            text.replace("[ ", "[")
            .replace(" ]", "]")
            .replace(" ", ",")
            .replace("I", "1j")
        )
    return values[0] if len(values) == 1 else values


def _read_numbers(text):
    """Numbers of a text "[ 1.5 2 ]" (ten times faster than eval), None for another text."""
    text = text.strip()
    if text[:1] != "[" or text[-1:] != "]":
        return None
    try:
        return [
            int(item) if item.lstrip("-").isdigit() else float(item)
            for item in text[1:-1].split()
        ]
    except ValueError:
        return None


def _bind_pyfemm(handler) -> dict[str, Callable[..., Any]]:
    """Functions of pyfemm (official) sending through a handler: the same code with the names
    of the handler for its connection (callfemm, callfemm_noeval) and its texts (num, doargs)

    pyfemm keeps one connection in its module; a handler has its own (parallel workers).
    """
    namespace = dict(vars(pyfemm))
    namespace["exp"] = exp  # Not imported by pyfemm (AWG)
    functions: dict[str, Callable[..., Any]] = {
        name: FunctionType(
            obj.__code__, namespace, name, obj.__defaults__, obj.__closure__
        )
        for name, obj in vars(pyfemm).items()
        if isinstance(obj, FunctionType) and obj.__module__ == pyfemm.__name__
    }
    namespace.update(functions)
    for name in ("callfemm", "callfemm_noeval", "num", "doargs"):
        namespace[name] = getattr(handler, name)
    return functions
