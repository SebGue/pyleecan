from __future__ import annotations

from typing import Any

import numpy as np
from pydantic import Field

from pyleecan._core.pyleecan_model import NDArray
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.elec_lut_dq import ElecLUTdq
from pyleecan.machine.machine import Machine
from pyleecan.output.lut_dq import LUTdq
from pyleecan.output.output import Output
from pyleecan.output.xoutput import XOutput
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.var_load_current import VarLoadCurrent
from pyleecan.use_case.use_case import UseCase
from pyleecan.use_case.use_case_lut_dq import UseCaseLUTdq


class UseCaseMTPA(UseCase):
    """Maximum Torque Per Ampere of a PMSM from its look-up table: at each speed and load rate, the dq currents of
    the largest torque within the voltage and current limits (``LUTdq.comp_MTPA``), then the electrical model of the
    table (``ElecLUTdq``) at these operating points (one ``VarLoadCurrent``, without magnetic model); values: the
    currents, voltages, torque, power and Joule losses by load rate and speed, and the ``results``.

    The table is a ``LUTdq`` or a ``UseCaseLUTdq``, run first at the same fidelity. The current is limited by
    ``Irms_max`` or by the current density ``Jrms_max`` in the stator conductors.

    Attributes
    ----------
    LUT : LUTdq | UseCaseLUTdq
        Look-up table of the machine, or its use case (run first)
    N0 : ndarray
        Speeds [rpm]
    load_rate : ndarray, default array([1.])
        Torques asked, as fractions of the maximum torque at each speed (1: the torque-speed curve; 0: no torque)
    Urms_max : float
        Maximum RMS phase voltage [Vrms]
    Irms_max : float or None, default None
        Maximum RMS phase current; None: given by Jrms_max [Arms]
    Jrms_max : float or None, default None
        Maximum RMS current density in the stator conductors; None: Irms_max given [A/m2]
    Tsta : float, default 20
        Average stator temperature, for the resistance of the winding [degC]
    n_interp : int, default 100, minimum 2
        Number of points of the search grid of the MTPA, shared between d and q in proportion to the table
    """

    LUT: LUTdq | UseCaseLUTdq
    N0: NDArray
    load_rate: NDArray = Field(default_factory=lambda: np.array([1.0]))
    Urms_max: float = Field(gt=0)
    Irms_max: float | None = Field(default=None, gt=0)
    Jrms_max: float | None = Field(default=None, gt=0)
    Tsta: float = 20
    n_interp: int = Field(default=100, ge=2)

    def get_Irms_max(self, *, machine: Machine) -> float:
        """Maximum RMS phase current: Irms_max, or Jrms_max times the conductor area of a phase path.

        Parameters
        ----------
        self : UseCaseMTPA
            a UseCaseMTPA object
        machine : Machine
            Machine of the table

        Returns
        -------
        Irms_max : float
            Maximum RMS phase current [Arms]
        """
        if (self.Irms_max is None) == (self.Jrms_max is None):
            raise ValueError(
                f"{self.name}: give the current limit by Irms_max or by Jrms_max (one of them)"
            )
        if self.Irms_max is not None:
            return self.Irms_max
        assert self.Jrms_max is not None  # Checked above
        winding = machine.stator.winding
        return self.Jrms_max * winding.conductor.comp_surface_active() * winding.Npcp

    def get_LUT(self) -> LUTdq:
        """Look-up table of the study (its use case already run by the call of the use case).

        Parameters
        ----------
        self : UseCaseMTPA
            a UseCaseMTPA object

        Returns
        -------
        LUT : LUTdq
            Look-up table with its grid
        """
        if not isinstance(self.LUT, LUTdq):
            raise TypeError(
                f"{self.name}: the table is computed by calling the use case (use_case() or"
                f' use_case(fidelity="fast")), not {type(self.LUT).__name__}'
            )
        if self.LUT.Id is None or self.LUT.Iq is None:
            self.LUT.comp_grid()
        return self.LUT

    def get_simu(self) -> Simu1:
        """Simulation of the MTPA: the operating points searched in the table, by load rate then speed, solved by the
        electrical model of the table (all outputs kept).

        Parameters
        ----------
        self : UseCaseMTPA
            a UseCaseMTPA object

        Returns
        -------
        simu : Simu1
            Simulation of the MTPA
        """
        LUT = self.get_LUT()
        machine = LUT.simu.machine.model_copy(deep=True)
        eec = EEC_PMSM(Tsta=self.Tsta)
        Rs = eec.comp_R1(machine=machine)
        Irms_max = self.get_Irms_max(machine=machine)
        OP = []
        for load_rate in np.atleast_1d(self.load_rate):
            for N0 in np.atleast_1d(self.N0):
                point = LUT.comp_MTPA(
                    N0=float(N0),
                    Rs=Rs,
                    Urms_max=self.Urms_max,
                    Irms_max=Irms_max,
                    load_rate=float(load_rate),
                    n_interp=self.n_interp,
                )
                OP.append([N0, point["Id"], point["Iq"]])
        simu = Simu1(name=self.name, machine=machine)
        simu.input = InputCurrent(OP=OPdq(N0=float(OP[0][0])), Nt_tot=8, Na_tot=64)
        simu.elec = ElecLUTdq(eec=eec, LUT_enforced=LUT, Tsta=self.Tsta)
        simu.var_simu = VarLoadCurrent(is_keep_all_output=True)
        simu.var_simu.set_OP_array(
            np.array(OP),
            "N0",
            "Id",
            "Iq",
            is_update_input=True,
            input_index=0,
            simu=simu,
        )
        return simu

    def get_values(self, *, output: Output) -> dict[str, Any]:
        """Values of the operating points by load rate and speed (n_load_rate, n_N0): "N0", "load_rate", "Id", "Iq",
        "Ud", "Uq" [Arms, Vrms], "I0", "U0" (RMS magnitudes), "Tem_av" [N.m], "Pem_av" [W], "Pj_losses" [W]; and
        the values asked (``results``).

        Parameters
        ----------
        self : UseCaseMTPA
            a UseCaseMTPA object
        output : Output
            Output of the simulation of the MTPA (XOutput, one output by operating point)

        Returns
        -------
        values : dict
            Values by name
        """
        if not isinstance(output, XOutput):
            raise TypeError(
                f"The output of a UseCaseMTPA is an XOutput, not {type(output).__name__}"
            )
        load_rate = np.atleast_1d(self.load_rate)
        N0 = np.atleast_1d(self.N0)
        shape = (load_rate.size, N0.size)
        columns: dict[str, list[float]] = {
            name: []
            for name in ("Id", "Iq", "Ud", "Uq", "Tem_av", "Pem_av", "Pj_losses")
        }
        for index in range(len(output)):
            elec = output.get_output(index).elec
            OP, Tem_av, Pem_av, Pj_losses = (
                elec.OP,
                elec.Tem_av,
                elec.Pem_av,
                elec.Pj_losses,
            )
            if OP is None or Tem_av is None or Pem_av is None or Pj_losses is None:
                raise ValueError(
                    f"{self.name}: the operating point {index} has no electrical output"
                )
            for name, value in OP.get_Id_Iq().items():
                columns[name].append(value)
            for name, value in OP.get_Ud_Uq().items():
                columns[name].append(value)
            columns["Tem_av"].append(Tem_av)
            columns["Pem_av"].append(Pem_av)
            columns["Pj_losses"].append(Pj_losses)
        values = {
            name: np.array(column, dtype=float).reshape(shape)
            for name, column in columns.items()
        }
        values["I0"] = np.hypot(values["Id"], values["Iq"])
        values["U0"] = np.hypot(values["Ud"], values["Uq"])
        values["N0"] = np.broadcast_to(N0, shape).copy()
        values["load_rate"] = np.broadcast_to(load_rate[:, None], shape).copy()
        return values | super().get_values(output=output)
