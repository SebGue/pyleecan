"""Gather the electric module outputs."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from pydantic import Field

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.electrical.eec import EEC
from pyleecan.import_data.import_gen_pwm import ImportGenPWM
from pyleecan.output.out_internal import OutInternal
from pyleecan.scidatatool.data import Data
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_nd import DataND
from pyleecan.scidatatool.data_time import DataTime
from pyleecan.simulation.op import OP as _field_type_OP

if TYPE_CHECKING:
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.normalization import Normalization


class OutElec(PyleecanModel):
    """Gather the electric module outputs

    Attributes
    ----------
    axes_dict : {Data} or None
        Dict containing axes data used for Electrical
        Default: None
    Is : DataND or None
        Stator currents DataTime object
        Unit: A; Default: None
    Ir : DataND or None
        Rotor currents as a function of time (each column correspond to one phase)
        Unit: A; Default: None
    logger_name : str
        Name of the logger to use
        Default: "pyleecan.Electrical"
    Pj_losses : float or None
        Electrical Joule losses
        Unit: W; Default: None
    Us : DataND or None
        Stator voltage as a function of time (each column correspond to one phase)
        Unit: V; Default: None
    internal : OutInternal or None
        OutInternal object containg outputs related to a specific model
        Default: None
    OP : OP or None
        Operating Point
        Default: None
    Pem_av : float or None
        Average Electromagnetic power
        Unit: W; Default: None
    Tem_av : float or None
        Average Electromagnetic torque
        Unit: N.m; Default: None
    phase_dir : int or None
        Rotation direction of the stator phases (phase_dir*(n-1)*pi/qs, default value given by PHASE_DIR_REF)
        Default: None; Minimum: -1; Maximum: 1
    current_dir : int or None
        Rotation direction of the stator currents (current_dir*2*pi*felec*time, default value given by CURRENT_DIR_REF)
        Default: None; Minimum: -1; Maximum: 1
    PWM : ImportGenPWM or None
        Object to generate PWM signal
        Default: None
    eec : EEC or None
        Electric Equivalent Circuit used for OP resolution
        Default: None
    P_out : float or None
        Output power
        Unit: W; Default: None
    Jrms : float or None
        RMS current density in slots
        Unit: A/m2; Default: None; Minimum: 0
    P_in : float or None
        Input power
        Unit: W; Default: None
    Arms : float or None
        RMS linear current density along airgap
        Unit: A/m; Default: None
    Erms : float or None
        RMS back-emf
        Unit: V; Default: None
    """

    axes_dict: dict[str, Data] | None = None
    """Dict containing axes data used for Electrical"""
    Is: DataND | None = Field(default=None, json_schema_extra={"unit": "A"})
    """Stator currents DataTime object"""
    Ir: DataND | None = Field(default=None, json_schema_extra={"unit": "A"})
    """Rotor currents as a function of time (each column correspond to one phase)"""
    logger_name: str = "pyleecan.Electrical"
    """Name of the logger to use"""
    Pj_losses: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Electrical Joule losses"""
    Us: DataND | None = Field(default=None, json_schema_extra={"unit": "V"})
    """Stator voltage as a function of time (each column correspond to one phase)"""
    internal: OutInternal | None = None
    """OutInternal object containg outputs related to a specific model"""
    OP: _field_type_OP | None = None
    """Operating Point"""
    Pem_av: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Average Electromagnetic power"""
    Tem_av: float | None = Field(default=None, json_schema_extra={"unit": "N.m"})
    """Average Electromagnetic torque"""
    phase_dir: int | None = Field(default=None, ge=-1, le=1)
    """Rotation direction of the stator phases (phase_dir*(n-1)*pi/qs, default value given by PHASE_DIR_REF)"""
    current_dir: int | None = Field(default=None, ge=-1, le=1)
    """Rotation direction of the stator currents (current_dir*2*pi*felec*time, default value given by CURRENT_DIR_REF)"""
    PWM: ImportGenPWM | None = None
    """Object to generate PWM signal"""
    eec: EEC | None = None
    """Electric Equivalent Circuit used for OP resolution"""
    P_out: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Output power"""
    Jrms: float | None = Field(default=None, ge=0, json_schema_extra={"unit": "A/m2"})
    """RMS current density in slots"""
    P_in: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Input power"""
    Arms: float | None = Field(default=None, json_schema_extra={"unit": "A/m"})
    """RMS linear current density along airgap"""
    Erms: float | None = Field(default=None, json_schema_extra={"unit": "V"})
    """RMS back-emf"""

    def comp_PWM_theoretical_frequencies(
        self, freq_max: float = 50e3
    ) -> tuple[np.ndarray, list[tuple[int, int]]]:
        """Theoretical frequencies of a continuous PWM (SPWM, SVPWM): the fundamental, and the sidebands
        n * fswi + k * felec around each multiple n of the switching frequency (k odd and not a multiple of 3 for
        n even, k even for n odd)

        Parameters
        ----------
        self : OutElec
            an OutElec object
        freq_max : float
            Maximum frequency [Hz]

        Returns
        -------
        freqs_th : ndarray
            Theoretical frequencies up to freq_max, sorted
        orders_list : list
            (n, k) orders of the sidebands (some above freq_max)
        """
        OP, PWM = self.OP, self.PWM
        if OP is None or PWM is None:
            raise FieldMissingError(
                "OutElec.OP or PWM is None: generate the input first (gen_input)"
            )
        felec = OP.get_felec()
        fswi = PWM.fswi
        freqs = [felec]
        orders_list = []

        # Number of sidebands on each side of a multiple of the switching frequency
        Nsb = 3
        for n in range(1, int(freq_max // fswi) + 1):
            if n % 2 == 0:
                # Even multiple of fswi: odd multiples of felec, except the multiples of 3
                for k in range(-2 * Nsb - 1, 2 * Nsb + 2, 2):
                    if k % 3 != 0:
                        freqs.append(n * fswi + k * felec)
                        orders_list.append((n, k))
            else:
                # Odd multiple of fswi: even multiples of felec
                for k in range(-2 * Nsb, 2 * Nsb + 1, 2):
                    if k != 0:
                        freqs.append(n * fswi + k * felec)
                        orders_list.append((n, k))

        freqs_th = np.sort(freqs)
        freqs_th = freqs_th[freqs_th <= freq_max]

        return freqs_th, orders_list

    def get_electrical(
        self,
        data_dict: dict,
        Time: Data | None = None,
        is_dqh: bool = False,
        is_fund_only: bool = False,
        is_harm_only: bool = False,
        is_freq: bool | None = None,
        output: Output | None = None,
    ) -> DataND:
        """Generic getter to return voltage/current as DataND object

        Parameters
        ----------
        self : OutElec
            an OutElec object
        data_dict: dict
            Requested quantity (name, unit, symbol 'U_s' / 'I_s', lam_label, Ad, Aq)
        Time : Data
            Time axis
        is_dqh : bool
            True to rotate in DQH frame
        is_fund_only : bool
            True to return only fundamental component
        is_harm_only : bool
            True to return only components at higher frequencies than fundamental component
        is_freq: bool
            True to calculate dqh transformation in frequency domain
        output : Output, optional
            Output of the simulation holding the object

        Returns
        -------
        obj: DataND
            Requested quantity
        """

        if is_fund_only and is_harm_only:
            raise Exception("is_fund_only and is_harm_only cannot be both True")

        # Get object from OutElec
        quantity = data_dict["symbol"].replace("_", "")
        obj = getattr(self, quantity)

        # Get requested quantity in data_dict
        if obj is None:
            axes_dict = self.axes_dict
            if axes_dict is None or output is None:
                raise ValueError(
                    f"OutElec.{quantity} is not computed: building it needs the axes (axes_dict)"
                    " and the output (output=)"
                )
            if Time is None:
                Time = axes_dict["time"]

            lamination = output.simu.machine.get_lam_by_label(data_dict["lam_label"])

            # Recalculate quantity
            qs = lamination.winding.qs
            phase_label = "phase_" + data_dict["lam_label"]
            Phase = axes_dict[phase_label].model_copy(deep=True)

            if is_freq:
                N = 1
                Freqs = Data1D(
                    name="freqs",
                    symbol="",
                    unit="Hz",
                    normalizations=dict(Time.normalizations or {}),
                    is_components=Time.is_components,
                    values=np.array([0]),
                )
                axes_list = [Freqs, Phase]
                DataClass = DataFreq
            else:
                N = Time.get_length(is_smallestperiod=True)
                Time_bis = Time.model_copy(deep=True)
                is_aper = False
                if "antiperiod" in Time_bis.symmetries:
                    is_aper = True
                    Time_bis.symmetries["period"] = Time_bis.symmetries.pop(
                        "antiperiod"
                    )
                axes_list = [Time_bis, Phase]
                DataClass = DataTime

            # Generate quantity according to Ad/Aq, Ah=0
            if (
                data_dict["Ad"] is not None
                and data_dict["Aq"] is not None
                and (data_dict["Ad"] != 0 or data_dict["Aq"] != 0)
            ):
                # Generate constant dqh values along time
                A_val = np.zeros((N, 3))
                A_val[:, 0] = data_dict["Ad"]
                A_val[:, 1] = data_dict["Aq"]
            else:
                # Enforce zero values in quantity
                A_val = np.zeros((N, qs))

            if qs != 3 and A_val.shape[1] != qs:
                # Case where qs>3, Phase axis contains qs labels but A_val matrix 2nd dimension relates to DQH (size 3 and not qs)
                Phase_dqh = axes_dict[phase_label].model_copy(deep=True)
                Phase_dqh.values = np.array(["D", "Q", "H"])
                axes_list[1] = Phase_dqh

            A_dqh: Any = DataClass(
                name=data_dict["name"],
                unit=data_dict["unit"],
                symbol=data_dict["symbol"],
                axes=axes_list,
                values=A_val,
            )

            # Check requested referential
            if is_dqh:
                obj = A_dqh
            elif is_freq:
                if self.current_dir is None or self.OP is None:
                    raise ValueError(
                        "The frequency transformation needs the rotation direction of the"
                        " currents (OutElec.current_dir) and the operating point (OutElec.OP)"
                    )
                obj = A_dqh.dqh2n(
                    n=qs,
                    current_dir=self.current_dir,
                    felec=self.OP.felec,
                    is_n_rms=False,
                    phase_dir=self.phase_dir,
                )
            else:
                obj = A_dqh.dqh2n(n=qs, is_n_rms=False, phase_dir=self.phase_dir)
                if is_aper:
                    obj.axes[0].symmetries["antiperiod"] = obj.axes[0].symmetries.pop(
                        "period"
                    )

        else:
            if Time is not None:
                # Interpolate values on Time vector
                obj = obj.get_data_along(
                    "time=axis_data", "phase", axis_data={"time": Time.get_values()}
                )

            if is_dqh:
                # Convert to DQH frame
                if is_freq:
                    if self.current_dir is None or self.OP is None:
                        raise ValueError(
                            "The frequency transformation needs the rotation direction of the"
                            " currents (OutElec.current_dir) and the operating point (OutElec.OP)"
                        )
                    # The frequency transformation whatever the class of the field
                    # (a DataDual has its own n2dqh, on its time data): as the
                    # legacy n2dqh_DataFreq function
                    obj = DataFreq.n2dqh(
                        obj,
                        is_dqh_rms=True,
                        phase_dir=self.phase_dir,
                        current_dir=self.current_dir,
                        felec=self.OP.get_felec(),
                    )
                else:
                    obj = obj.n2dqh(is_dqh_rms=True, phase_dir=self.phase_dir)

        if is_fund_only or is_harm_only:
            if Time is None and not is_dqh:
                # Copy object to leave original object unchanged
                obj = obj.model_copy(deep=True)

            # Fundamental is at felec in ABC frame, 0Hz in dqh frame
            OP = self.OP
            if OP is None:
                raise ValueError(
                    "The operating point is not set (OutElec.OP): give it to the input of the simulation"
                )
            felec = (1 - int(is_dqh)) * OP.get_felec()
            # Get data object with quantity harmonics higher than fundamental component
            obj = obj.get_data_along("freqs", "phase")
            # Get index of fundamental frequency
            Freqs = obj.axes[0]
            freqs = Freqs.get_values()
            ifund = np.argmin(np.abs(freqs - felec))

            if is_fund_only:
                # Keep only fundamental frequency
                Freqs_fund = Data1D(
                    name=Freqs.name,
                    symbol=Freqs.symbol,
                    unit=Freqs.unit,
                    normalizations=Freqs.normalizations,
                    is_components=Freqs.is_components,
                    values=np.array([freqs[ifund]]),
                )
                obj.axes[0] = Freqs_fund
                obj.values = obj.values[ifund, ...]

            elif is_harm_only:
                # Find all indices
                iharm = [ii for ii in range(freqs.size) if ii != ifund]
                # Remove fundamental frequency component
                Freqs_harm = Data1D(
                    name=Freqs.name,
                    symbol=Freqs.symbol,
                    unit=Freqs.unit,
                    normalizations=Freqs.normalizations,
                    is_components=Freqs.is_components,
                    values=freqs[iharm],
                )
                obj.axes[0] = Freqs_harm
                obj.values = obj.values[iharm, ...]

        return obj

    def get_Is(
        self,
        Time: Data | None = None,
        is_dqh: bool = False,
        is_fund_only: bool = False,
        is_harm_only: bool = False,
        is_freq: bool | None = None,
        *,
        output: Output,
    ) -> DataND:
        """Return the stator current DataND object

        Parameters
        ----------
        self : OutElec
            an OutElec object
        Time : Data
            Time axis
        is_dqh : bool
            True to rotate in DQH frame
        is_fund_only : bool
            True to return only fundamental component
        is_harm_only : bool
            True to return only components at higher frequencies than fundamental component
        is_freq: bool
            True to calculate dqh transformation in frequency domain
        output : Output
            Output of the simulation holding the object

        Returns
        -------
        Is: DataND
            stator current
        """

        OP = self.OP
        if OP is None:
            raise ValueError(
                "The operating point is not set (OutElec.OP): give it to the input of the simulation"
            )
        label = output.simu.machine.stator.get_label(machine=output.simu.machine)
        Idq_dict = OP.get_Id_Iq()

        data_dict = {
            "name": "Stator current",
            "unit": "A",
            "symbol": "I_s",
            "lam_label": label,
            "Ad": Idq_dict["Id"],
            "Aq": Idq_dict["Iq"],
        }

        Is = self.get_electrical(
            data_dict,
            Time=Time,
            is_dqh=is_dqh,
            is_fund_only=is_fund_only,
            is_harm_only=is_harm_only,
            is_freq=is_freq,
            output=output,
        )

        return Is

    def get_Jrms(self, output: Output | None = None) -> float:
        """Return the stator current density rms value

        Parameters
        ----------
        self : OutElec
            an OutElec object
        output : Output, optional
            Output of the simulation holding the object

        Returns
        -------
        Jrms: float
            stator current density rms value [A/m^2]
        """

        if self.Jrms is None:
            if output is None:
                raise ValueError(
                    "OutElec.get_Jrms needs the output (output=) to compute Jrms"
                )
            OP = self.OP
            if OP is None:
                raise ValueError(
                    "The operating point is not set (OutElec.OP): give it to the input of the simulation"
                )
            machine = output.simu.machine

            Swire = machine.stator.winding.conductor.comp_surface_active()
            Npcp = machine.stator.winding.Npcp

            Idq_dict = OP.get_Id_Iq()

            self.Jrms = np.sqrt(Idq_dict["Id"] ** 2 + Idq_dict["Iq"] ** 2) / (
                Swire * Npcp
            )

        return self.Jrms

    def get_Nr(self, Time: Data | None = None) -> np.ndarray:
        """Create speed in function of time vector Nr

        Parameters
        ----------
        self : OutElec
            An OutElec object
        Time : Data
            a time axis (SciDataTool Data object)

        Returns
        -------
        Nr: ndarray
            speed in function of time
        """

        if Time is None:
            if self.axes_dict is not None and "time" in self.axes_dict:
                Time = self.axes_dict["time"]
            else:
                raise Exception('You must define "time" property before calling get_Nr')

        N0 = None if self.OP is None else self.OP.get_N0()
        if N0 is None:
            raise Exception('You must define "N0" before calling get_Nr')

        # Same speed for every timestep
        Nr = N0 * np.ones(Time.get_length(is_smallestperiod=True))

        return Nr

    def get_Us(
        self,
        Time: Data | None = None,
        is_dqh: bool = False,
        is_fund_only: bool = False,
        is_harm_only: bool = False,
        is_freq: bool | None = None,
        *,
        output: Output,
    ) -> DataND:
        """Return the fundamental stator voltage as DataND object

        Parameters
        ----------
        self : OutElec
            an OutElec object
        Time : Data
            Time axis
        is_dqh : bool
            True to rotate in DQH frame
        is_fund_only : bool
            True to return only fundamental component
        is_harm_only : bool
            True to return only components at higher frequencies than fundamental component
        is_freq: bool
            True to calculate dqh transformation in frequency domain
        output : Output
            Output of the simulation holding the object

        Returns
        -------
        Us: DataND
            stator voltage
        """

        OP = self.OP
        if OP is None:
            raise ValueError(
                "The operating point is not set (OutElec.OP): give it to the input of the simulation"
            )
        label = output.simu.machine.stator.get_label(machine=output.simu.machine)
        Udq_dict = OP.get_Ud_Uq()

        data_dict = {
            "name": "Stator voltage",
            "unit": "V",
            "symbol": "U_s",
            "lam_label": label,
            "Ad": Udq_dict["Ud"],
            "Aq": Udq_dict["Uq"],
        }

        Us = self.get_electrical(
            data_dict,
            Time=Time,
            is_dqh=is_dqh,
            is_fund_only=is_fund_only,
            is_harm_only=is_harm_only,
            is_freq=is_freq,
            output=output,
        )

        return Us

    def store(self, out_dict: dict, *, output: Output) -> None:
        """Store the standard outputs of Electrical that are temporarily in out_dict as arrays into OutElec as Data object

        Parameters
        ----------
        self : OutElec
            the OutElec object to update
        out_dict : dict
            Dict containing all electrical quantities that have been calculated in EEC
        output : Output
            Output of the simulation holding the object

        """

        machine = output.simu.machine
        OP = self.OP
        if OP is None:
            raise ValueError(
                "The operating point is not set (OutElec.OP): give it to the input of the simulation"
            )

        # Store Id, Iq, Ud, Uq in OP
        OP.set_Id_Iq(Id=out_dict["Id"], Iq=out_dict["Iq"])
        OP.set_Ud_Uq(Ud=out_dict["Ud"], Uq=out_dict["Uq"])

        self.Pj_losses = out_dict["Pj_losses"]
        self.Tem_av = out_dict["Tem_av"]
        self.Pem_av = out_dict["Pem_av"]
        self.get_Jrms(output=output)

        if "Ir" in out_dict and OP.get_slip() != 0:
            # Calculate rotor currents for each bar
            p = machine.get_pole_pair_number()
            Zr = machine.rotor.get_Zs()
            rotor_lab = machine.rotor.get_label(machine=machine)
            if self.axes_dict is None:
                raise ValueError(
                    "The axes are not computed (OutElec.axes_dict): the rotor currents need them"
                )
            Phase = self.axes_dict["phase_" + rotor_lab]

            Time = self.axes_dict["time"]

            angle_bars = Phase.get_values(is_smallestperiod=True)

            phase_dir = output.elec.phase_dir
            if phase_dir is None:
                raise ValueError(
                    "The rotation direction of the phases is not set (OutElec.phase_dir)"
                )
            d_angle = machine.stator.comp_angle_d_axis(machine=machine)

            # Get rotor current fundamental given by EEC
            if phase_dir == -1:
                Ir_fund = np.conj(out_dict["Ir"])
            else:
                Ir_fund = out_dict["Ir"]
            # Get phase angle of stator mmf fundamental
            phimax = 2 * np.pi - p * d_angle
            # Mechanical phase of first bar: q-axis phase + half of rotor slot pitch
            PhiMech = phimax + np.pi / 2 + p * np.pi / Zr

            Ir_val = np.zeros((2, angle_bars.size), dtype=complex)
            Ir_val[1, :] = Ir_fund * np.exp(
                -phase_dir * 1j * (p * angle_bars + PhiMech)
            )

            felec_rot = OP.get_felec() * OP.get_slip()

            norm_freq: dict[str, Normalization] = {}
            if Time.normalizations is not None and len(Time.normalizations) > 0:
                for key, val in Time.normalizations.items():
                    norm_freq[key] = val.model_copy(deep=True)

            Freqs = Data1D(
                name="freqs",
                symbol="",
                unit="Hz",
                values=np.array([0, felec_rot]),
                normalizations=norm_freq,
            )

            self.Ir = DataFreq(
                name="Rotor current",
                unit="A",
                symbol="Ir",
                axes=[Freqs, Phase],
                values=Ir_val,
            )

            # Ir = self.Ir.get_data_along(
            #     "time=axis_data",
            #     "phase[smallestperiod]",
            #     axis_data={"time": Time.get_values()},
            # )

            # Ir.plot_3D_Data("time", "phase", is_shading_flat=True)

        if "Is" in out_dict:
            # Currents of the PWM voltage (all harmonics, the fundamental included)
            self.Is = out_dict["Is"]

        if "Us" in out_dict:
            # PWM voltage
            self.Us = out_dict["Us"]
