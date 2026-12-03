from __future__ import annotations

from typing import TYPE_CHECKING, cast

import numpy as np
from pydantic import Field

from pyleecan._core.lazy_modules import plt
from pyleecan._core.errors import FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan.electrical.eec import EEC
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.scidatatool.data_time import DataTime

if TYPE_CHECKING:
    from pyleecan.machine.machine import Machine
    from pyleecan.output.lut_dq import LUTdq
    from pyleecan.output.lut_dq_grid import LUTdqGrid
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data_nd import DataND
    from pyleecan.scidatatool.normalization import Normalization


class EEC_PMSM(EEC):
    """Electrical Equivalent Circuit of Permanent Magnet Synchronous Machines

    Attributes
    ----------
    Ld : float or None
        Stator winding secant inductance along d-axis
        Unit: H; Default: None
    Lq : float or None
        Stator winding secant inductance along q-axis
        Unit: H; Default: None
    Phid : float or None
        Stator winding flux along d-axis
        Unit: Wb; Default: None
    Phiq : float or None
        Stator winding flux along q-axis
        Unit: Wb; Default: None
    Phid_mag : float or None
        Stator winding flux along d-axis in open-circuit (rotor flux linkage)
        Unit: Wb; Default: None
    Phiq_mag : float or None
        Stator winding flux along q-axis in open-circuit (rotor flux linkage)
        Unit: Wb; Default: None
    Ld_inc : float or None
        Stator winding incremental inductance along d-axis
        Unit: H; Default: None
    Lq_inc : float or None
        Stator winding incremental inductance along q-axis
        Unit: H; Default: None
    """

    Ld: float | None = Field(default=None, json_schema_extra={"unit": "H"})
    """Stator winding secant inductance along d-axis"""
    Lq: float | None = Field(default=None, json_schema_extra={"unit": "H"})
    """Stator winding secant inductance along q-axis"""
    Phid: float | None = Field(default=None, json_schema_extra={"unit": "Wb"})
    """Stator winding flux along d-axis"""
    Phiq: float | None = Field(default=None, json_schema_extra={"unit": "Wb"})
    """Stator winding flux along q-axis"""
    Phid_mag: float | None = Field(default=None, json_schema_extra={"unit": "Wb"})
    """Stator winding flux along d-axis in open-circuit (rotor flux linkage)"""
    Phiq_mag: float | None = Field(default=None, json_schema_extra={"unit": "Wb"})
    """Stator winding flux along q-axis in open-circuit (rotor flux linkage)"""
    Ld_inc: float | None = Field(default=None, json_schema_extra={"unit": "H"})
    """Stator winding incremental inductance along d-axis"""
    Lq_inc: float | None = Field(default=None, json_schema_extra={"unit": "H"})
    """Stator winding incremental inductance along q-axis"""

    def clear_parameters(self) -> None:
        """Clear all the parameters of an EEC_PMSM

        Parameters
        ----------
        self : EEC_PMSM
            An EEC_PMSM object
        """

        self.R1 = None
        self.Phid = None
        self.Phiq = None
        self.Phid_mag = None
        self.Phiq_mag = None
        self.Ld = None
        self.Lq = None
        self.Ld_inc = None
        self.Lq_inc = None
        self.Xkr_skinS, self.Xke_skinS = 1, 1
        self.Xkr_skinR, self.Xke_skinR = 1, 1

    @staticmethod
    def comp_BEMF_harmonics(Phi_A, Phi_B, Phi_C, delta, time, is_test=False):
        """
        Compute the back electromotive force harmonics from magnet fluxes (PMSM)

        Parameters
        ----------
        Phi_A : ndarray
            Flux linkage of the phase A [Wb]
        Phi_B : ndarray
            Flux linkage of the phase B [Wb]
        Phi_C : ndarray
            Flux linkage of the phase C [Wb]
        delta : ndarray
            Electrical angle of the rotor [rad]
        time : ndarray
            Time vector [s]
        is_test : bool
            True to replace the signals by an example, plotted

        Returns
        -------
        E_d, E_q, E_h : ndarray
            Back emf harmonics of the d, q and h axes [V]
        freqs_d, freqs_q, freqs_h : ndarray
            Frequencies of these harmonics [Hz]
        """

        # Park transformation (keep the amplitude factor=2/3)
        Phi_d = (
            2
            / 3
            * (
                Phi_A * np.cos(delta)
                + Phi_B * np.cos(delta - 2 * np.pi / 3)
                + Phi_C * np.cos(delta + 2 * np.pi / 3)
            )
        )
        Phi_q = (
            2
            / 3
            * (
                -Phi_A * np.sin(delta)
                - Phi_B * np.sin(delta - 2 * np.pi / 3)
                - Phi_C * np.sin(delta + 2 * np.pi / 3)
            )
        )
        Phi_h = 2 / 3 * 1 / 2 * (Phi_A + Phi_B + Phi_C)

        # Create time vector in form of DataLinspace
        time_axis = DataLinspace(
            name="time",
            unit="s",
            initial=0,
            final=time[-1],
            number=len(time),
            include_endpoint=True,
        )

        # Load Phi into DataTime
        # Phi_A_data = DataTime(
        #     name="Phi_A",
        #     symbol="Phi_A",
        #     unit="Wb",
        #     normalizations=None,
        #     axes=[time_axis],
        #     values=Phi_A,
        # )

        # Phi_B_data = DataTime(
        #     name="Phi_B",
        #     symbol="Phi_B",
        #     unit="Wb",
        #     normalizations=None,
        #     axes=[time_axis],
        #     values=Phi_B,
        # )
        # Phi_C_data = DataTime(
        #     name="Phi_C",
        #     symbol="Phi_C",
        #     unit="Wb",
        #     normalizations=None,
        #     axes=[time_axis],
        #     values=Phi_C,
        # )

        Phi_d_data = DataTime(
            name="Phi_d",
            symbol="Phi_d",
            unit="Wb",
            normalizations=None,
            axes=[time_axis],
            values=Phi_d,
        )

        Phi_q_data = DataTime(
            name="Phi_q",
            symbol="Phi_q",
            unit="Wb",
            normalizations=None,
            axes=[time_axis],
            values=Phi_q,
        )
        Phi_h_data = DataTime(
            name="Phi_h",
            symbol="Phi_h",
            unit="Wb",
            normalizations=None,
            axes=[time_axis],
            values=Phi_h,
        )

        # Phi_q_data.plot_2D_Data("time")
        # Phi_q_data.plot_2D_Data("freqs", type_plot='curve')
        # plt.show()

        # Calculate FFT for Phi on the dq0 frame
        d = Phi_d_data.get_along("freqs")
        freqs_d = d["freqs"]
        complx_d = d["Phi_d"]

        q = Phi_q_data.get_along("freqs")
        freqs_q = q["freqs"]
        complx_q = q["Phi_q"]

        h = Phi_h_data.get_along("freqs")
        freqs_h = h["freqs"]
        complx_h = h["Phi_h"]

        # Calculate back-emf (E) on dq0 frame
        E_d = -2 * np.pi * freqs_q * complx_q + 2 * np.pi * freqs_d * complx_d * 1j
        E_q = 2 * np.pi * freqs_d * complx_d + 2 * np.pi * freqs_q * complx_q * 1j
        E_h = 2 * np.pi * freqs_h * complx_h * 1j

        if is_test:
            # Example:
            N = 10000
            # sample spacing
            T = 1.0 / 20000
            time = np.linspace(0.0, N * T, N, endpoint=False)
            Phi_A = (
                0.5 * np.cos(50.0 * 2.0 * np.pi * time)
                + 0.001 * np.cos(100 * 2.0 * np.pi * time)
                + 0.0009 * np.cos(150 * 2.0 * np.pi * time)
            )
            Phi_B = (
                0.5 * np.cos(50.0 * 2.0 * np.pi * time - 2 * np.pi / 3)
                + 0.001 * np.cos(100 * 2.0 * np.pi * time - 2 * np.pi / 3)
                + 0.0009 * np.cos(150 * 2.0 * np.pi * time - 2 * np.pi / 3)
            )
            Phi_C = (
                0.5 * np.cos(50.0 * 2.0 * np.pi * time + 2 * np.pi / 3)
                + 0.001 * np.cos(100 * 2.0 * np.pi * time + 2 * np.pi / 3)
                + 0.0009 * np.cos(150 * 2.0 * np.pi * time + 2 * np.pi / 3)
            )
            delta = 50.0 * 2.0 * np.pi * time

            E_d, E_q, E_h, freqs_d, freqs_q, freqs_h = EEC_PMSM.comp_BEMF_harmonics(
                Phi_A=Phi_A, Phi_B=Phi_B, Phi_C=Phi_C, delta=delta, time=time
            )

            fig, axs = plt.subplots(3)
            axs[0].plot(freqs_d, abs(E_d))
            axs[1].plot(freqs_q, abs(E_q))
            axs[2].plot(freqs_h, abs(E_h))
            plt.show()

        return E_d, E_q, E_h, freqs_d, freqs_q, freqs_h

    def comp_joule_losses(self, out_dict: dict, machine: Machine) -> dict:
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            a Machine object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        qs = machine.stator.winding.qs
        Id, Iq = out_dict["Id"], out_dict["Iq"]
        R1 = self.R1

        # Id and Iq are in RMS
        Pj_losses = qs * R1 * (Id**2 + Iq**2)

        out_dict["Pj_losses"] = Pj_losses

        return out_dict

    def comp_Ld(self, *, machine: Machine) -> None:
        """Compute and set the stator winding inductance along d-axis for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        machine : Machine
            Machine of the equivalent circuit

        """

        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        Id = OP.get_Id_Iq()["Id"]
        if Id not in [None, 0]:
            if self.Phid is None:
                self.comp_Phidq(machine=machine)
            if self.Phid_mag is None:
                self.comp_Phidq_mag(machine=machine)
            Phid, Phid_mag = self.Phid, self.Phid_mag
            if Phid is None or Phid_mag is None:
                raise FieldMissingError(
                    f"{type(self).__name__}.Phid cannot be computed: the operating point has no Iq_ref"
                )
            self.Ld = (Phid - Phid_mag) / Id
        else:
            self.Ld = None

    def comp_Lq(self, *, machine: Machine) -> None:
        """Compute and set the stator winding inductance along q-axis for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        machine : Machine
            Machine of the equivalent circuit

        """

        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        Iq = OP.get_Id_Iq()["Iq"]
        if Iq not in [None, 0]:
            if self.Phiq is None:
                self.comp_Phidq(machine=machine)
            if self.Phiq_mag is None:
                self.comp_Phidq_mag(machine=machine)
            Phiq, Phiq_mag = self.Phiq, self.Phiq_mag
            if Phiq is None or Phiq_mag is None:
                raise FieldMissingError(
                    f"{type(self).__name__}.Phiq cannot be computed: the operating point has no Id_ref"
                )
            self.Lq = (Phiq - Phiq_mag) / Iq
        else:
            self.Lq = None

    def comp_parameters(self, *, machine: Machine) -> None:
        """Compute and set the parameter attributes of the EEC that are not set:
        resistance, skin effect factors, inductance, fluxlinkage and back emf

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        machine : Machine
            Machine of the equivalent circuit

        """

        # Check that OP and temperature are set
        assert self.OP is not None
        assert self.Tsta is not None

        if self.type_skin_effect:
            # Update skin effect
            self.comp_skin_effect(machine=machine)

        # Compute stator winding resistance
        if self.R1 is None:
            self.comp_R1(machine=machine)

        # Compute stator winding flux in open-circuit
        if self.Phid_mag is None or self.Phiq_mag is None:
            self.comp_Phidq_mag(machine=machine)

        # Compute stator winding flux
        if self.Phid is None or self.Phiq is None:
            self.comp_Phidq(machine=machine)

        # Compute stator winding inductance along d-axis
        if self.Ld is None:
            self.comp_Ld(machine=machine)

        # Compute stator winding inductance along q-axis
        if self.Lq is None:
            self.comp_Lq(machine=machine)

    def comp_Phidq(self, *, machine: Machine) -> None:
        """Compute and set the stator winding flux for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        machine : Machine
            Machine of the equivalent circuit

        """
        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        Phid, Phiq = None, None
        Idq_dict = OP.get_Id_Iq()

        if Idq_dict["Id"] is not None and Idq_dict["Iq"] is not None:
            if self.Ld is not None and self.Phid_mag is not None:
                # Calculate Phid from available data
                Phid = self.Ld * Idq_dict["Id"] + self.Phid_mag

            if self.Lq is not None and self.Phiq_mag is not None:
                # Calculate Phiq from available data
                Phiq = self.Lq * Idq_dict["Iq"] + self.Phiq_mag

            if Phid is None or Phiq is None:
                # Calculate Phid and Phiq for the given Id/Iq
                Phi_dqh_mean = self.comp_fluxlinkage(OP=OP, machine=machine)[0]

            if Phid is None:
                Phid = Phi_dqh_mean[0]  # * self.Xke_skinS

            if Phiq is None:
                Phiq = Phi_dqh_mean[1]  # * self.Xke_skinS

        self.Phid = Phid
        self.Phiq = Phiq

    def comp_Phidq_mag(self, *, machine: Machine) -> None:
        """Compute and set the stator winding flux in open-circuit for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        machine : Machine
            Machine of the equivalent circuit

        """
        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        OP_oc = OP.model_copy(deep=True)
        OP_oc.Id_ref = 0
        OP_oc.Iq_ref = 0

        Phi_dqh_mag_mean = self.comp_fluxlinkage(OP=OP_oc, machine=machine)[0]

        self.Phid_mag = float(Phi_dqh_mag_mean[0])
        self.Phiq_mag = float(Phi_dqh_mag_mean[1])

    def comp_torque_sync_rel(
        self, *, machine: Machine
    ) -> tuple[float | np.ndarray, float | np.ndarray]:
        """Calculate synchronous and reluctant torque

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        machine : Machine
            Machine of the equivalent circuit

        Returns
        ------
        Tem_sync : float or ndarray
            Synchronous torque [N.m]
        Tem_rel : float or ndarray
            Reluctant torque [N.m]
        """

        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        qs = machine.stator.winding.qs
        p = machine.get_pole_pair_number()

        Id = OP.get_Id_Iq()["Id"]
        Iq = OP.get_Id_Iq()["Iq"]
        Phid = self.Phid
        Phiq = self.Phiq

        if self.Phid_mag is None:
            # Recalculate dqh flux due to permanent magnets
            self.comp_Phidq_mag(machine=machine)

        Phid_mag = self.Phid_mag
        if Phid is None or Phiq is None or Phid_mag is None:
            raise FieldMissingError(
                f"{type(self).__name__}: Phid and Phiq are not computed: call comp_parameters first"
            )

        Tem_sync = qs * p * Phid_mag * Iq

        Tem_rel = qs * p * ((Phid - Phid_mag) * Iq - Phiq * Id)

        return Tem_sync, Tem_rel

    def solve(self) -> dict:
        """Compute the parameters dict for the equivalent electrical circuit
        cf "Advanced Electrical Drives, analysis, modeling, control"
        Rik de doncker, Duco W.J. Pulle, Andre Veltman, Springer edition::

                         <---                               --->
             -----R-----wsLqIq----              -----R-----wsLdId----
            |                     |            |                     |
            |                     |            |                    BEMF
            |                     |            |                     |
             ---------Id----------              ---------Iq----------

                     --->                               --->
                      Ud                                 Uq

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        Returns
        -------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        ws = 2 * np.pi * OP.get_felec()

        out_dict = {}

        if OP.get_Ud_Uq()["Ud"] is not None:
            # Voltage driven
            # Impedance matrix
            R1 = self.R1
            Ld, Lq = self.Ld, self.Lq
            if R1 is None or Ld is None or Lq is None:
                raise FieldMissingError(
                    f"{type(self).__name__}: R1, Ld and Lq are not computed: call comp_parameters first"
                )
            XR = np.array([[R1, -ws * Lq], [ws * Ld, R1]])
            # Back emf array
            if self.Phid_mag is not None:
                Phiq_mag = self.Phiq_mag
                if Phiq_mag is None:
                    raise FieldMissingError(
                        f"{type(self).__name__}: Phiq_mag is not computed: call comp_parameters first"
                    )
                XE = np.array([-ws * Phiq_mag, ws * self.Phid_mag])
            else:
                XE = np.array([0, 0])
            # Voltage array
            XU = np.array(
                [
                    OP.get_Ud_Uq()["Ud"],
                    OP.get_Ud_Uq()["Uq"],
                ]
            )
            # Solve system to get current array
            XI = np.linalg.solve(XR, XU - XE)

            # Store values in out_dict
            out_dict["Id"] = XI[0]
            out_dict["Iq"] = XI[1]
            out_dict["Ud"] = OP.get_Ud_Uq()["Ud"]
            out_dict["Uq"] = OP.get_Ud_Uq()["Uq"]

        elif OP.get_Id_Iq()["Id"] is not None:
            # Current Driven
            R1, Phid, Phiq = self.R1, self.Phid, self.Phiq
            if R1 is None or Phid is None or Phiq is None:
                raise FieldMissingError(
                    f"{type(self).__name__}: R1, Phid and Phiq are not computed: call comp_parameters first"
                )
            Ud = R1 * OP.get_Id_Iq()["Id"] - ws * Phiq
            Uq = R1 * OP.get_Id_Iq()["Iq"] + ws * Phid
            out_dict["Ud"] = Ud
            out_dict["Uq"] = Uq
            out_dict["Id"] = OP.get_Id_Iq()["Id"]
            out_dict["Iq"] = OP.get_Id_Iq()["Iq"]

        else:
            raise Exception("Cannot solve EEC if both voltage or current are not given")

        return out_dict

    def solve_PWM(
        self,
        output: Output,
        *,
        Us: DataND,
        is_skin_effect_inductance: bool = False,
        is_filter_freqs: bool = False,
        rtol: float = 1e-6,
    ) -> dict:
        """Stator currents of the PWM voltage: the circuit solved in the dqh frame for each voltage harmonic, the
        fundamental included (0 Hz in the dqh frame, with the voltage of the magnets)

        The harmonics use the incremental inductances (``Ld_inc``, ``Lq_inc``, given by a look-up table on a grid;
        the secant ones without), the coupling terms the secant inductances.

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        output: Output
            An Output object
        Us : DataND
            Stator voltage over frequencies (and time) and phases (``Electrical.gen_drive``)
        is_skin_effect_inductance : bool
            True to include skin effect on inductance
        is_filter_freqs : bool
            True to leave out the harmonics whose magnitude is lower than rtol times the largest one
        rtol : float
            Relative tolerance of the filter of the harmonics

        Returns
        -------
        out_dict : dict
            "Is": stator currents (DataDual) on the time axis of the simulation; "Id", "Iq", "Ud", "Uq": the
            fundamental (0 Hz in the dqh frame)
        """
        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        R1, Ld, Lq = self.R1, self.Ld, self.Lq
        if R1 is None or Ld is None or Lq is None:
            raise FieldMissingError(
                f"{type(self).__name__}: R1, Ld and Lq are not computed: call comp_parameters first"
            )
        phase_dir, current_dir = output.elec.phase_dir, output.elec.current_dir
        axes_dict = output.elec.axes_dict
        if phase_dir is None or current_dir is None or axes_dict is None:
            raise FieldMissingError(
                "OutElec.phase_dir, current_dir or axes_dict is None: generate the input first (gen_input)"
            )
        get_logger(self).info("Calculating PWM current harmonics")

        # Get fundamental frequency
        felec = OP.get_felec()

        # Get stator winding phase number
        machine = output.simu.machine
        qs = machine.stator.winding.qs

        # Get stator voltage harmonics in dqh frame: the transformation of the spectrum whatever the class of
        # Us (a DataDual has its own n2dqh, on its time data), as OutElec.get_electrical
        Us_dqh = DataFreq.n2dqh(
            cast("DataFreq", Us),
            is_dqh_rms=True,
            phase_dir=phase_dir,
            current_dir=current_dir,
            felec=felec,
        )
        result = Us_dqh.get_along("freqs", "phase")
        Udqh_val = result[Us_dqh.symbol]
        freqs_dqh = result["freqs"]

        if is_filter_freqs:
            # Filter Udqh_val zeros values
            Udqh_norm = np.linalg.norm(Udqh_val, axis=-1)
            Iamp = Udqh_norm > rtol * Udqh_norm.max()
            freqs_dqh = freqs_dqh[Iamp]
            Udqh_val = Udqh_val[Iamp, :]

        Ifund = np.where(np.abs(freqs_dqh) < 1e-4)[0]
        if Ifund.size == 0:
            raise ValueError(
                "The PWM voltage has no fundamental (0 Hz in the dqh frame): check PWM.U0"
            )
        Ifund = Ifund[0]

        if self.type_skin_effect:
            CondS = machine.stator.winding.conductor
            # Calculate skin effect coefficient on stator resistance
            Xkr_skinS = CondS.comp_skin_effect_resistance(
                freq=freqs_dqh,
                T_op=self.Tsta,
                T_ref=20,
                winding=machine.stator.winding,
                lam=machine.stator,
            )
            if is_skin_effect_inductance:
                # Calculate skin effect coefficient on stator inductances
                Xke_skinS = CondS.comp_skin_effect_inductance(
                    freq=freqs_dqh,
                    T_op=self.Tsta,
                    T_ref=20,
                    winding=machine.stator.winding,
                    lam=machine.stator,
                )
            else:
                Xke_skinS = 1
        else:
            Xkr_skinS, Xke_skinS = 1, 1

        # Apply skin effect coefficient (incremental inductances: the secant ones without look-up table)
        Rs = R1 * Xkr_skinS
        Ld_inc = (Ld if self.Ld_inc is None else self.Ld_inc) * Xke_skinS
        Lq_inc = (Lq if self.Lq_inc is None else self.Lq_inc) * Xke_skinS
        Ld_sec = Ld * Xke_skinS
        Lq_sec = Lq * Xke_skinS

        # Calculate impedances to solve linear system for all frequencies (dq model of Wenli Liang's thesis)
        # Pulsation of the harmonics in the direction of the currents (the frame of the transformation turns with
        # them): with the other direction, each harmonic would get the impedance of the one 2 * felec away
        we = 2 * np.pi * felec
        wh = current_dir * 2 * np.pi * freqs_dqh
        a = Rs + 1j * wh * Ld_inc
        b = -we * Lq_sec
        c = we * Ld_sec
        d = Rs + 1j * wh * Lq_inc
        det = a * d - c * b

        # Second member: voltage, and the back-emf of the magnets at 0 Hz (as solve)
        Vd = np.array(Udqh_val[:, 0])
        Vq = np.array(Udqh_val[:, 1])
        if self.Phid_mag is not None:
            Vq[Ifund] -= we * self.Phid_mag
        if self.Phiq_mag is not None:
            Vd[Ifund] += we * self.Phiq_mag

        # Calculate current harmonics
        Idqh_val = np.zeros((freqs_dqh.size, qs), dtype=complex)
        Idqh_val[:, 0] = (d * Vd - b * Vq) / det
        Idqh_val[:, 1] = (-c * Vd + a * Vq) / det

        # Create frequency axis
        if Us_dqh.axes is None:
            raise FieldMissingError(
                "DataFreq.axes is None: the PWM voltage has no axes"
            )
        Freqs_PWM = Us_dqh.axes[0]

        norm_freq: dict[str, Normalization] = {}
        if Freqs_PWM.normalizations is not None and len(Freqs_PWM.normalizations) > 0:
            for key, val in Freqs_PWM.normalizations.items():
                norm_freq[key] = val.model_copy(deep=True)

        Freqs = Data1D(
            name=Freqs_PWM.name,
            symbol=Freqs_PWM.symbol,
            unit=Freqs_PWM.unit,
            values=freqs_dqh,
            normalizations=norm_freq,
        )

        # Create DataFreq in DQH Frame
        Is_dqh = DataFreq(
            name="Stator current",
            unit="A",
            symbol="I_s",
            axes=[Freqs, Us_dqh.axes[1].model_copy(deep=True)],
            values=Idqh_val,
        )

        # Convert I_dqh spectrum back to stator frame
        Is_df = Is_dqh.dqh2n(
            n=qs,
            phase_dir=phase_dir,
            current_dir=current_dir,
            felec=felec,
            is_n_rms=False,
        )

        # Currents on the time axis of the simulation, with their spectrum
        Is_dt = Is_df.get_data_along(
            "time=axis_data",
            "phase[]",
            axis_data={"time": axes_dict["time"].get_values()},
        )

        return {
            "Is": Is_dt.to_datadual(datafreq=Is_df),
            "Ud": Udqh_val[Ifund, 0].real,
            "Uq": Udqh_val[Ifund, 1].real,
            "Id": Idqh_val[Ifund, 0].real,
            "Iq": Idqh_val[Ifund, 1].real,
        }

    def update_from_grid(self, LUT_grid: LUTdqGrid, *, machine: Machine) -> None:
        """Set the parameters of the EEC at its operating point from a look-up table on a grid: resistance,
        flux linkages, secant and incremental inductances

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        LUT_grid : LUTdqGrid
            a LUTdqGrid object
        machine : Machine
            Machine of the equivalent circuit
        """
        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        if self.type_skin_effect:
            self.comp_skin_effect(machine=machine)
        self.comp_R1(machine=machine)

        Idq = OP.get_Id_Iq()
        Id, Iq = Idq["Id"], Idq["Iq"]
        self.Phid_mag = LUT_grid.phidm
        self.Phiq_mag = 0
        self.Phid = LUT_grid.interp("phid", Id, Iq)
        self.Phiq = LUT_grid.interp("phiq", Id, Iq)
        self.Ld = LUT_grid.interp("Lds", Id, Iq)
        self.Lq = LUT_grid.interp("Lqs", Id, Iq)
        self.Ld_inc = LUT_grid.interp("Ldi", Id, Iq)
        self.Lq_inc = LUT_grid.interp("Lqi", Id, Iq)

    def update_from_ref(self, LUT_ref: LUTdq, *, machine: Machine) -> None:
        """Compute and set the parameter attributes of the EEC from a reference LUT:
        resistance, skin effect factors, inductance, fluxlinkage and back emf

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        LUT_ref : LUTdq
            a LUTdq object
        machine : Machine
            Machine of the equivalent circuit

        """

        OP = self.OP
        if OP is None:
            raise FieldMissingError(
                f"{type(self).__name__}.OP is not set: the electrical model sets it, or set the operating point"
            )
        if self.type_skin_effect:
            # Update skin effect
            self.comp_skin_effect(machine=machine)

        eec_ref = LUT_ref.get_eec()

        if eec_ref is None:
            eec_ref = type(self)()

        Tsta_ref, Trot_ref = eec_ref.Tsta, eec_ref.Trot
        Xkr_skinS_ref, Xke_skinS_ref = eec_ref.Xkr_skinS, eec_ref.Xke_skinS
        # Xkr_skinR_ref, Xke_skinR_ref = eec_ref.Xkr_skinR, eec_ref.Xke_skinR

        Idq_dict = OP.get_Id_Iq()
        Id = Idq_dict["Id"]
        Iq = Idq_dict["Iq"]

        # Update stator winding resistance
        if eec_ref.R1 is None:
            self.comp_R1(machine=machine)
        else:
            self.comp_R1(
                R1_ref=eec_ref.R1 / Xkr_skinS_ref, T_ref=Tsta_ref, machine=machine
            )

        # Update stator winding flux in open-circuit
        Phi_dqh_mag = LUT_ref.get_Phi_dqh_mag_mean()
        if Phi_dqh_mag is not None:
            self.Phid_mag = Phi_dqh_mag[0]
            self.Phiq_mag = Phi_dqh_mag[1]

        # Compute stator winding flux
        Phi_dqh = np.asarray(LUT_ref.interp_Phi_dqh(Id=Id, Iq=Iq))
        self.Phid = Phi_dqh[0]
        self.Phiq = Phi_dqh[1]

        # Compute stator winding inductance
        Ldqh = LUT_ref.get_L_dqh(Id=Id, Iq=Iq, Phi_dqh=Phi_dqh)
        if Ldqh is not None:
            self.Ld = Ldqh[0]
            self.Lq = Ldqh[1]
