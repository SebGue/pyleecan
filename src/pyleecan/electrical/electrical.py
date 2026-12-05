from __future__ import annotations

from typing import TYPE_CHECKING, Any, cast

import numpy as np

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.electrical.eec import EEC
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.eec_scim import EEC_SCIM
from pyleecan.loss.utils.models import get_loss_models_elec
from pyleecan.machine.machine_ipmsm import MachineIPMSM
from pyleecan.machine.machine_scim import MachineSCIM
from pyleecan.machine.machine_sipmsm import MachineSIPMSM
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_time import DataTime

if TYPE_CHECKING:
    from pyleecan.loss.loss_model import LossModel
    from pyleecan.machine.machine import Machine
    from pyleecan.output.out_loss import LossName
    from pyleecan.output.output import Output


class Electrical(PyleecanModel):
    """Electrical model: the equivalent circuit of the machine at the operating point.

    The parameters of the equivalent circuit are given or computed (``comp_parameters``); ElecLUTdq and
    ElecLUTslip interpolate them in a look-up table.

    Attributes
    ----------
    eec : EEC or None, default None
        Electrical Equivalent Circuit
    logger_name : str, default "Pyleecan.Electrical"
        Name of the logger to use
    freq_max : float, default 40000
        Maximum frequency to calculate voltage and current harmonics [Hz]
    Tsta : float, default 20
        Average stator temperature for Electrical calculation [deg Celsius]
    Trot : float, default 20
        Average rotor temperature for Electrical calculation [deg Celsius]
    type_skin_effect : int, default 1
        Skin effect for resistance and inductance
    is_skin_effect_inductance : bool, default True
        True to include skin effect on inductance if type_skin_effect != False
    """

    eec: EEC | None = None
    logger_name: str = "Pyleecan.Electrical"
    freq_max: float = 40000
    Tsta: float = 20
    Trot: float = 20
    type_skin_effect: int = 1
    is_skin_effect_inductance: bool = True

    def comp_power(self, out_dict: dict, machine):
        """Compute the electrical average power.

        Parameters
        ----------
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
        """Compute the electrical average torque.

        Parameters
        ----------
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
        """Generate the drive for the equivalent electrical circuit (only PWM drive for now).

        The PWM signal is computed on its own fine time axis (``PWM.fs``), its spectrum filtered, then the voltage
        is given on the time axis of the simulation (with the filtered spectrum).

        Parameters
        ----------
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
            raise FieldMissingError(
                "Cannot calculate PWM voltage if PWM.U0 is None or 0"
            )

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
            Us_df = cast(  # Along frequency
                DataFreq, Us_dt.get_data_along("freqs<" + str(self.freq_max), "phase")
            )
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
        Us_dt_simu = cast(
            "DataTime",  # Along time
            Us_dt.get_data_along(
                "time=axis_data",
                "phase[]",
                axis_data={"time": output.elec.axes_dict["time"].get_values()},
            ),
        )
        return {"Us": Us_dt_simu.to_datadual(datafreq=Us_df)}

    def get_loss_models(
        self, *, machine: Machine, type_skin_effect: int = 1
    ) -> dict[LossName, LossModel]:
        """Loss models of the losses of the electrical model: the Joule losses of the stator winding, if any.

        As the ones of ``LossFEA`` (``pyleecan.loss.utils.models.get_loss_models_elec``); the magnetic losses are
        the ones of the magnetic model (``Magnetics.get_loss_models``).

        Parameters
        ----------
        machine : Machine
            Machine of the simulation (its stator winding)
        type_skin_effect : int
            Skin effect of the resistance (0 to ignore it, 1 to consider it)

        Returns
        -------
        loss_dict : dict
            Loss models by name of the losses ("stator joule")
        """
        groups = (
            ["stator winding"]
            if getattr(machine.stator, "winding", None) is not None
            else []
        )
        models = get_loss_models_elec(groups, type_skin_effect=type_skin_effect)
        return cast("dict[LossName, LossModel]", models)

    def run(self, *, output: Output) -> None:
        """Run the Electrical module.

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

        eec = self.eec
        if eec is None:
            # Default EEC of the type of machine
            if isinstance(machine, MachineSCIM):
                eec = EEC_SCIM()
            elif isinstance(machine, (MachineSIPMSM, MachineIPMSM)):
                eec = EEC_PMSM()
            else:
                raise ValueError(
                    f"No default equivalent circuit for a {type(machine).__name__}: set Electrical.eec"
                )
        elif isinstance(machine, MachineSCIM) and not isinstance(eec, EEC_SCIM):
            raise ValueError(
                f"The equivalent circuit of a SCIM is an EEC_SCIM, not {type(eec).__name__}"
            )
        elif isinstance(machine, (MachineSIPMSM, MachineIPMSM)) and not isinstance(
            eec, EEC_PMSM
        ):
            raise ValueError(
                f"The equivalent circuit of a PMSM is an EEC_PMSM, not {type(eec).__name__}"
            )

        # The EEC of the output, at the operating point and temperatures of the model
        eec_out = eec.model_copy(deep=True)
        output.elec.eec = eec_out
        eec_out.Tsta = self.Tsta
        eec_out.Trot = self.Trot
        eec_out.OP = OP
        self.set_eec_parameters(eec_out, machine=machine)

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

    def set_eec_parameters(self, eec: EEC, *, machine: Machine) -> None:
        """Set the parameters of the equivalent circuit at its operating point: the ones given, the others computed
        (``comp_parameters``); the models of a look-up table interpolate them in it.

        Parameters
        ----------
        eec : EEC
            Equivalent circuit of the output, at the operating point and temperatures of the model
        machine : Machine
            Machine of the simulation
        """
        eec.comp_parameters(machine=machine)
