# v2
# Experimental pydantic model generated from Generator/ClassesRef/Simulation/InputVoltage.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import numpy as np
from pydantic import Field

from pyleecan.classes_common.errors import InputError
from pyleecan.classes_common.logger_context import get_logger
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.import_data.import_gen_pwm import ImportGenPWM
from pyleecan.Classes_pydantic.output.out_elec import OutElec
from pyleecan.Classes_pydantic.simulation.input import (
    CURRENT_DIR_REF,
    PHASE_DIR_REF,
    ROT_DIR_REF,
    Input,
)
from pyleecan.Classes_pydantic.simulation.simulation import Simulation

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.output.output import Output
    from pyleecan.Classes_pydantic.simulation.simulation import Simulation


class InputVoltage(Input):
    """Input to start the electrical module with voltage input

    Attributes
    ----------
    rot_dir : int or None
        Rotation direction of the rotor (rot_dir*N0, default value given by ROT_DIR_REF)
        Default: None; Minimum: -1; Maximum: 1
    angle_rotor_initial : float
        Initial angular position of the rotor at t=0
        Default: 0
    PWM : ImportGenPWM or None
        Object to generate PWM signal
        Default: None
    phase_dir : int or None
        Rotation direction of the stator phase (phase_dir*(n-1)*pi/qs, default value given by PHASE_DIR_REF)
        Default: None; Minimum: -1; Maximum: 1
    current_dir : int or None
        Rotation direction of the stator currents (current_dir*2*pi*felec*time, default value given by CURRENT_DIR_REF)
        Default: None; Minimum: -1; Maximum: 1
    is_periodicity_t : bool
        True to compute voltage/currents only on one time periodicity (use periodicities defined in axes_dict[time])
        Default: False
    is_periodicity_a : bool
        True to compute voltage/currents only on one angle periodicity (use periodicities defined in axes_dict[angle])
        Default: False
    is_generator : bool
        True if machine is used as a generator
        Default: False
    """

    rot_dir: int | None = Field(default=None, ge=-1, le=1)
    """Rotation direction of the rotor (rot_dir*N0, default value given by ROT_DIR_REF)"""
    angle_rotor_initial: float = 0
    """Initial angular position of the rotor at t=0"""
    PWM: ImportGenPWM | None = None
    """Object to generate PWM signal"""
    phase_dir: int | None = Field(default=None, ge=-1, le=1)
    """Rotation direction of the stator phase (phase_dir*(n-1)*pi/qs, default value given by PHASE_DIR_REF)"""
    current_dir: int | None = Field(default=None, ge=-1, le=1)
    """Rotation direction of the stator currents (current_dir*2*pi*felec*time, default value given by CURRENT_DIR_REF)"""
    is_periodicity_t: bool = False
    """True to compute voltage/currents only on one time periodicity (use periodicities defined in axes_dict[time])"""
    is_periodicity_a: bool = False
    """True to compute voltage/currents only on one angle periodicity (use periodicities defined in axes_dict[angle])"""
    is_generator: bool = False
    """True if machine is used as a generator"""

    _package: ClassVar[str] = "Simulation"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Simulation.InputVoltage.gen_input
    def gen_input(
        self, simu: Simulation | None = None, output: Output | None = None
    ) -> None:
        """Generate the input for the electrical module (electrical output filled with voltage)

        Parameters
        ----------
        self : InputVoltage
            An InputVoltage object
        simu : Simulation, optional
            Simulation holding the input (default: the parent)
        output : Output, optional
            Output of the simulation (default: the parent of the simulation)
        """
        simu = container_or_parent(self, simu, "simu")
        output = container_or_parent(self, output, "output", depth=2)

        # Get the simulation
        if not isinstance(simu, Simulation):
            raise InputError(
                self.__class__.__name__ + " object should be inside a Simulation object"
            )

        # Get output
        if output is None:
            raise InputError("Simulation object should be inside an Output object")

        logger = get_logger(self)

        # Create the correct Output object
        outelec = OutElec()
        output.elec = outelec
        outgeo = output.geo

        # Replace N0=0 by 0.1 rpm
        if self.OP.N0 == 0:
            self.OP.N0 = 0.1
            logger.debug("Updating N0 from 0 [rpm] to 0.1 [rpm] in gen_input")
        # Check that felec/N0 can be computed (both stored in the operating
        # point: the later calls need no machine)
        p = simu.machine.get_pole_pair_number()
        self.OP.get_felec(p=p)
        if self.OP.N0 is None:
            self.OP.get_N0(p=p)
        outelec.OP = self.OP.copy()

        # Set rotor rotation direction
        if self.rot_dir is None:
            self.rot_dir = ROT_DIR_REF
        elif self.rot_dir not in [-1, 1]:
            raise Exception("Cannot enforce rot_dir other than +1 or -1")
        outgeo.rot_dir = self.rot_dir

        # Set current rotation direction
        if self.current_dir is None:
            self.current_dir = CURRENT_DIR_REF
        elif self.current_dir not in [-1, 1]:
            raise Exception("Cannot enforce current_dir other than +1 or -1")
        outelec.current_dir = self.current_dir

        # Set phase rotation direction
        if self.phase_dir is None:
            self.phase_dir = PHASE_DIR_REF
        elif self.phase_dir not in [-1, 1]:
            raise Exception("Cannot enforce phase_dir other than +1 or -1")
        outelec.phase_dir = self.phase_dir

        # Check if stator magnetomotive force direction is consistent with rotor direction
        mmf_dir = simu.machine.stator.comp_mmf_dir(
            current_dir=self.current_dir, phase_dir=self.phase_dir, machine=simu.machine
        )
        if mmf_dir != -self.rot_dir:
            # Switch phase direction to reverse rotation direction
            self.phase_dir = -self.phase_dir
            logger.info(
                "Reverse the two last stator current phases to reverse rotation direction of stator mmf fundamental according to rotor direction"
            )
        outelec.phase_dir = self.phase_dir

        # Set rotor initial angular position
        if self.angle_rotor_initial in [0, None]:
            # Calculate initial position according to machine properties
            self.angle_rotor_initial = simu.machine.comp_angle_rotor_initial()
        output.geo.angle_rotor_initial = self.angle_rotor_initial

        # Calculate time, angle and phase axes and store them in OutGeo
        outgeo.axes_dict = self.comp_axes(
            axes_list=["time", "angle"],
            is_periodicity_a=False,
            is_periodicity_t=False,
            output=output,
            simu=simu,
        )

        # Create time axis for electrical model including periodicity
        outelec.axes_dict = self.comp_axes(
            axes_list=["time", "phase_S", "phase_R"],
            axes_dict_in=outgeo.axes_dict,
            is_periodicity_a=self.is_periodicity_a,
            is_periodicity_t=self.is_periodicity_t,
            output=output,
            simu=simu,
        )

        if (
            self.is_generator
            and outelec.OP.Tem_av_ref is None
            and outelec.OP.Pem_av_in is not None
        ):
            # Get reference torque function of reference power and speed
            outelec.OP.Tem_av_ref = outelec.OP.Pem_av_in / (
                2 * np.pi * outelec.OP.N0 / 60
            )

        if (
            not self.is_generator
            and outelec.OP.Tem_av_ref is None
            and outelec.OP.Pem_av_ref is not None
        ):
            # Get reference torque function of reference power and speed
            outelec.OP.Tem_av_ref = outelec.OP.Pem_av_ref / (
                2 * np.pi * outelec.OP.N0 / 60
            )

        # Generate PWM signal
        if self.PWM is not None:
            outelec.PWM = self.PWM.copy()
            Udq_dict = outelec.OP.get_Ud_Uq()
            Ud_ref, Uq_ref = Udq_dict["Ud"], Udq_dict["Uq"]
            # Check PWM phase voltage consistency in voltage driven mode
            if Ud_ref is not None or Uq_ref is not None:
                U0c = Ud_ref + 1j * Uq_ref
                if (
                    self.PWM.U0 is not None
                    and outelec.PWM.Phi0 is not None
                    and (
                        outelec.PWM.U0 != abs(U0c) or outelec.PWM.Phi0 != np.angle(U0c)
                    )
                ):
                    logger.warning("Enforcing PWM.U0 = Ud_ref + jUq_ref")
                outelec.PWM.U0 = abs(U0c)
                outelec.PWM.Phi0 = np.angle(U0c)
            # Fill generator with simu data
            felec = self.OP.get_felec()
            qs = simu.machine.stator.winding.qs
            outelec.PWM.f = felec
            outelec.PWM.qs = qs
            outelec.PWM.phase_dir = outelec.phase_dir
            outelec.PWM.current_dir = outelec.current_dir
            # Take sampling frequency as 2*fmax to catch fmax components
            outelec.PWM.fs = 2 * outelec.PWM.fmax
            # Set PWM duration as 2*p times the electrical period (to increase frequency resolution)
            outelec.PWM.duration = 2 * simu.machine.get_pole_pair_number() / felec

    # Inlined from Methods.Simulation.InputVoltage.set_Ud_Uq
    def set_Ud_Uq(self, U0: float, Phi0: float) -> None:
        """Set Ud_ref and Uq_ref according to U0, Phi0

        Parameters
        ----------
        self : InputVoltage
            An InputVoltage object
        U0 : float
            Voltage amplitude [Arms]
        Phi0 : float
            Voltage phase [rad]
        """

        self.OP.Ud_ref = U0 * np.cos(Phi0)
        self.OP.Uq_ref = U0 * np.sin(Phi0)
        if abs(self.OP.Ud_ref) < 1e-10:
            self.OP.Ud_ref = 0
        if abs(self.OP.Uq_ref) < 1e-10:
            self.OP.Uq_ref = 0
