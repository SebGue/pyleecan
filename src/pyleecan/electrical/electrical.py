from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from pydantic import Field

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.electrical.eec import EEC
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.eec_scim import EEC_SCIM
from pyleecan.machine.machine_ipmsm import MachineIPMSM
from pyleecan.machine.machine_scim import MachineSCIM
from pyleecan.machine.machine_sipmsm import MachineSIPMSM
from pyleecan.output.lut import LUT
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_time import DataTime

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class Electrical(PyleecanModel):
    """Electric module object for electrical equivalent circuit simulation

    Attributes
    ----------
    eec : EEC or None
        Electrical Equivalent Circuit
        Default: None
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Electrical"
    freq_max : float
        Maximum frequency to calculate voltage and current harmonics
        Unit: Hz; Default: 40000
    LUT_enforced : LUT or None
        Look-Up Tables to update equivalent circuit parameters
        Default: None
    Tsta : float
        Average stator temperature for Electrical calculation
        Unit: deg Celsius; Default: 20
    Trot : float
        Average rotor temperature for Electrical calculation
        Unit: deg Celsius; Default: 20
    type_skin_effect : int
        Skin effect for resistance and inductance
        Default: 1
    is_skin_effect_inductance : bool
        True to include skin effect on inductance if type_skin_effect != False
        Default: True
    """

    eec: EEC | None = None
    """Electrical Equivalent Circuit"""
    logger_name: str = "Pyleecan.Electrical"
    """Name of the logger to use"""
    freq_max: float = Field(default=40000, json_schema_extra={"unit": "Hz"})
    """Maximum frequency to calculate voltage and current harmonics"""
    LUT_enforced: LUT | None = None
    """Look-Up Tables to update equivalent circuit parameters"""
    Tsta: float = Field(default=20, json_schema_extra={"unit": "deg Celsius"})
    """Average stator temperature for Electrical calculation"""
    Trot: float = Field(default=20, json_schema_extra={"unit": "deg Celsius"})
    """Average rotor temperature for Electrical calculation"""
    type_skin_effect: int = 1
    """Skin effect for resistance and inductance"""
    is_skin_effect_inductance: bool = True
    """True to include skin effect on inductance if type_skin_effect != False"""

    def comp_power(self, out_dict: dict, machine):
        """Compute the electrical average power

        Parameters
        ----------
        self : Electrical
            an Electrical object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            Machine of the simulation

        Returns
        -------
        out_dict : dict
            Dict of the outputs, with the power
        """

        qs = machine.stator.winding.qs
        Id, Iq = out_dict["Id"], out_dict["Iq"]
        Ud, Uq = out_dict["Ud"], out_dict["Uq"]

        # All quantities are in RMS
        Pem_av = qs * (Ud * Id + Uq * Iq)

        out_dict["Pem_av"] = Pem_av

        return out_dict

    def comp_torque(self, out_dict: dict, N0):
        """Compute the electrical average torque

        Parameters
        ----------
        self : Electrical
            an Electrical object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        N0 : float
            Rotation speed [rpm]

        Returns
        -------
        out_dict : dict
            Dict of the outputs, with the torque
        """

        omega = 2 * np.pi * N0 / 60

        P = out_dict["Pem_av"]

        Tem_av = (P - out_dict["Pj_losses"]) / omega

        out_dict["Tem_av"] = Tem_av

        return out_dict

    def gen_drive(self, output: Output) -> dict:
        """Generate the drive for the equivalent electrical circuit (only PWM drive for now)

        The PWM signal is computed on its own fine time axis (``PWM.fs``), its spectrum filtered, then the voltage
        is given on the time axis of the simulation (with the filtered spectrum).

        Parameters
        ----------
        self : Electrical
            an Electrical object
        output : Output
            an Output object

        Returns
        -------
        out_dict : dict
            "Us": stator voltage (DataDual) on the time axis of the simulation, with the filtered spectrum
        """

        get_logger(self).info("Calculating PWM voltage")

        p = output.simu.machine.get_pole_pair_number()

        # Get PWM object
        PWM = output.elec.PWM
        if PWM is None:
            raise FieldMissingError("OutElec.PWM is None: the output has no PWM drive")
        if output.elec.axes_dict is None:
            raise FieldMissingError(
                "OutElec.axes_dict is None: the electrical axes are not computed"
            )

        if PWM.U0 in [0, None]:
            raise Exception("Cannot calculate PWM voltage if PWM.U0 is None or 0")

        # Get operating point
        OP = output.elec.OP

        if PWM.is_star:
            # Calculate modulation index to account for quick variations
            M_I = PWM.get_modulation_index()

            # Number of points depends on modulation index
            PWM.fs /= max([M_I, 0.05])

        # Number of points depends on modulation index
        Nt_tot = int(PWM.fs * PWM.duration)

        # Get time axis
        input_class: Any = type(output.simu.input)
        input_pwm = input_class(
            OP=OP,
            Nt_tot=Nt_tot,
            t_final=PWM.duration,
            current_dir=output.elec.current_dir,
            rot_dir=output.geo.rot_dir,
        )
        Time_PWM = input_pwm.comp_axis_time(p, per_t=1, is_antiper_t=False)

        # Generate PWM signal
        Uabc = PWM.get_data(is_norm=False, Time=Time_PWM)[0]

        # Get phase axis
        stator_label = output.simu.machine.stator.get_label(machine=output.simu.machine)
        Phase = output.elec.axes_dict["phase_" + stator_label]

        # Create DataTime object
        Us_dt = DataTime(
            name="Stator voltage",
            symbol="U_s",
            unit="V",
            axes=[Time_PWM, Phase],
            values=Uabc,
        )

        if PWM.typePWM in [7, 8]:
            # Continuous PWM (SVPWM, SPWM): spectrum on the theoretical frequencies (fundamental and sidebands
            # of the switching frequency), without the spectral leakage of the FFT
            freqs_th, _ = output.elec.comp_PWM_theoretical_frequencies(self.freq_max)
            Us_df = Us_dt.filter_spectral_leakage(freqs_th)
        else:
            # Get DataFreq object and frequency axis by taking FFT
            Us_df = Us_dt.get_data_along("freqs<" + str(self.freq_max), "phase")
        Freqs = Us_df.axes[0]
        freqs = Freqs.get_values()

        # Filter frequencies with low amplitude and create new frequency axis
        Un_norm = np.linalg.norm(Us_df.values, axis=-1)
        Iamp_n = Un_norm > 1e-3 * Un_norm.max()
        Us_df.axes[0] = Data1D(
            name=Freqs.name,
            unit=Freqs.unit,
            symbol=Freqs.symbol,
            values=freqs[Iamp_n],
            normalizations=Freqs.normalizations,
            is_components=False,
            symmetries=Freqs.symmetries,
        )
        Us_df.values = Us_df.values[Iamp_n, :]

        # Voltage on the time axis of the simulation, with the filtered spectrum
        Us_dt_simu = Us_dt.get_data_along(
            "time=axis_data",
            "phase[]",
            axis_data={"time": output.elec.axes_dict["time"].get_values()},
        )
        return {"Us": Us_dt_simu.to_datadual(datafreq=Us_df)}

    def run(self, *, output: Output) -> None:
        """Run the Electrical module

        Parameters
        ----------
        output : Output
            Output of the simulation
        """

        OP = output.elec.OP
        if OP is None:
            raise FieldMissingError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        get_logger(self).info("Starting Electric module")

        machine = output.simu.machine

        if self.eec is None:
            # Init EEC depending on machine type
            if isinstance(machine, MachineSCIM):
                self.eec = EEC_SCIM()
            elif isinstance(machine, (MachineSIPMSM, MachineIPMSM)):
                self.eec = EEC_PMSM()
            else:
                raise Exception(
                    f"No default equivalent circuit for a {type(machine).__name__}: set Electrical.eec"
                )
        else:
            # Check that EEC is consistent with machine type
            if isinstance(machine, MachineSCIM) and not isinstance(self.eec, EEC_SCIM):
                raise Exception(
                    "Cannot run Electrical model if machine is SCIM and eec is not EEC_SCIM"
                )
            elif isinstance(machine, (MachineSIPMSM, MachineIPMSM)) and not isinstance(
                self.eec, EEC_PMSM
            ):
                raise Exception(
                    "Cannot run Electrical model if machine is PMSM and eec is not EEC_PMSM"
                )

        # Initialize all the parameters of the EEC
        eec_out = self.eec.model_copy(deep=True)  # Keep reference
        output.elec.eec = eec_out  # For parent setup
        # EEC will be computed on:
        eec_out.Tsta = self.Tsta
        eec_out.Trot = self.Trot
        eec_out.OP = OP

        # Import cycle: output.lut_dq imports this module
        from pyleecan.output.lut_dq_grid import LUTdqGrid

        # LUT should contains a full EEC at given OP/T
        if isinstance(self.LUT_enforced, LUTdqGrid) and isinstance(eec_out, EEC_PMSM):
            eec_out.clear_parameters()  # Parameters of the grid
            eec_out.type_skin_effect = self.type_skin_effect
            eec_out.update_from_grid(self.LUT_enforced, machine=machine)
        elif self.LUT_enforced is not None:
            eec_out.clear_parameters()  # Remove eec enforced parameters to use LUT ones
            elec_ref = self.LUT_enforced.simu.elec
            if elec_ref is None or elec_ref.eec is None:
                raise FieldMissingError(
                    "The simulation of the look-up table has no equivalent circuit (LUT.simu.elec.eec)"
                )
            eec_out.type_skin_effect = elec_ref.eec.type_skin_effect
            eec_out.update_from_ref(self.LUT_enforced, machine=machine)
        else:
            # Compute/Enforce parameters of the electrical equivalent circuit
            eec_out.comp_parameters(machine=machine)

        if output.elec.PWM is None:
            # Solve the electrical equivalent circuit for fundamental only
            out_dict = eec_out.solve()
        else:
            # Generate voltage signal (PWM signal generation is the only strategy for now)
            if output.elec.PWM.U0 is None:
                # Current driven mode
                # Solve the electrical equivalent circuit for fundamental current
                # to get fundamental phase voltage
                out_dict = eec_out.solve()
                U0c = out_dict["Ud"] + 1j * out_dict["Uq"]
                output.elec.PWM.U0 = abs(U0c)
                output.elec.PWM.Phi0 = np.angle(U0c)

            # Calculate PWM voltage
            out_dict = self.gen_drive(output)

            # Currents of every voltage harmonic, the fundamental included (0 Hz in the dqh frame)
            out_dict |= eec_out.solve_PWM(
                output,
                Us=out_dict["Us"],
                is_skin_effect_inductance=self.is_skin_effect_inductance
                and self.type_skin_effect != 0,
            )

        # Compute losses due to Joule effects
        out_dict = eec_out.comp_joule_losses(out_dict, machine)

        # Compute electromagnetic power
        out_dict = self.comp_power(out_dict, machine)

        # Compute torque
        self.comp_torque(out_dict, OP.get_N0())

        # Store electrical quantities contained in out_dict in OutElec, as Data object if necessary
        output.elec.store(out_dict, output=output)
