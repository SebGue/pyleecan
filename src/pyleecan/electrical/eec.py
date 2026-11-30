from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.errors import AbstractClassError, FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.magnetics.magnetics import Magnetics
from pyleecan.simulation.op import OP
from pyleecan.simulation.op import OP as _field_type_OP

if TYPE_CHECKING:
    import numpy as np

    from pyleecan.machine.machine import Machine
    from pyleecan.output.lut_dq import LUTdq
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data_freq import DataFreq
    from pyleecan.scidatatool.data_nd import DataND
    from pyleecan.simulation.op import OP as _OP


class EEC(PyleecanModel):
    """Equivalent Electrical Circuit abstract class

    Attributes
    ----------
    type_skin_effect : int
        Skin effect for resistance and inductance
        Default: 1
    OP : OP or None
        Operating Point
        Default: None
    Tsta : float or None
        Average stator temperature for operational EEC calculation
        Unit: deg Celsius; Default: 20
    Trot : float or None
        Average rotor temperature for operational EEC calculation
        Unit: deg Celsius; Default: 20
    Xkr_skinS : float
        Skin effect coefficient for resistances at stator side
        Default: 1
    Xke_skinS : float
        Skin effect coefficient for inductances at stator side
        Default: 1
    Xkr_skinR : float
        Skin effect coefficient for resistances at rotor side
        Default: 1
    Xke_skinR : float
        Skin effect coefficient for inductances at rotor side
        Default: 1
    R1 : float or None
        Stator phase resistance
        Unit: Ohm; Default: None
    fluxlink : Magnetics or None
        Magnetic model for flux linkage calculation
        Default: None
    """

    type_skin_effect: int = 1
    """Skin effect for resistance and inductance"""
    OP: _field_type_OP | None = None
    """Operating Point"""
    Tsta: float | None = Field(default=20, json_schema_extra={"unit": "deg Celsius"})
    """Average stator temperature for operational EEC calculation"""
    Trot: float | None = Field(default=20, json_schema_extra={"unit": "deg Celsius"})
    """Average rotor temperature for operational EEC calculation"""
    Xkr_skinS: float = 1
    """Skin effect coefficient for resistances at stator side"""
    Xke_skinS: float = 1
    """Skin effect coefficient for inductances at stator side"""
    Xkr_skinR: float = 1
    """Skin effect coefficient for resistances at rotor side"""
    Xke_skinR: float = 1
    """Skin effect coefficient for inductances at rotor side"""
    R1: float | None = Field(default=None, json_schema_extra={"unit": "Ohm"})
    """Stator phase resistance"""
    fluxlink: Magnetics | None = None
    """Magnetic model for flux linkage calculation"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def Phid(self) -> Any: ...
        @Phid.setter
        def Phid(self, value: Any) -> None: ...

        @property
        def Phiq(self) -> Any: ...
        @Phiq.setter
        def Phiq(self, value: Any) -> None: ...

        @property
        def Phid_mag(self) -> Any: ...
        @Phid_mag.setter
        def Phid_mag(self, value: Any) -> None: ...

        @property
        def Phiq_mag(self) -> Any: ...
        @Phiq_mag.setter
        def Phiq_mag(self, value: Any) -> None: ...

        def clear_parameters(self, *args: Any, **kwargs: Any) -> None: ...

    # Inlined from Methods.Simulation.EEC.comp_fluxlinkage
    def comp_fluxlinkage(
        self, machine: Machine, OP: _OP | None = None, Nt_tot=None
    ) -> tuple[np.ndarray, DataND]:
        """Compute flux linkage using magnetic model in self.fluxlink

        Parameters
        ----------
        self : EEC
            an EEC object
        machine: Machine
            a Machine object
        OP: OP
            an OP object
        Nt_tot:
            Number of time steps for magnetic calculation

        Returns
        ----------
        Phi_dqh_mean: ndarray
            Flux linkage in dqh frame
        Phi_wind: DataND
            Stator flux linkage Data object
        """

        # Local import: avoids circular imports
        from pyleecan.magnetics.mag_femm import MagFEMM
        from pyleecan.simulation.input_current import InputCurrent
        from pyleecan.simulation.simu1 import Simu1

        if self.fluxlink is None:
            mag_model = MagFEMM()
        else:
            mag_model = self.fluxlink.model_copy(deep=True)

        get_logger(self).info("Compute flux linkage with FEMM")

        simu_name = "FluxLinkFEMM"
        if machine.name not in [None, ""]:
            simu_name = machine.name + "_FluxLinkFEMM"

        # Define simulation
        p = machine.get_pole_pair_number()
        simu = Simu1(elec=None, name=simu_name, machine=machine)

        simu.input = InputCurrent(OP=OP, Na_tot=200 * p)
        simu.mag = mag_model
        if Nt_tot is not None:
            simu.input.Nt_tot = Nt_tot
        else:
            simu.input.Nt_tot = int(max(getattr(simu.mag, "nb_worker") * 5, 10) * p)

        # Run Simulation
        out = simu.run()

        # Post-Process
        stator_label = machine.stator.get_label(machine=machine)

        if out.mag.Phi_wind is None:
            raise FieldMissingError(
                "OutMag.Phi_wind is None: the simulation stored no winding flux linkage"
            )
        Phi_wind: Any = out.mag.Phi_wind[stator_label]

        Phidqh = Phi_wind.n2dqh(phase_dir=out.elec.phase_dir)
        Phi_dqh_mean = Phidqh.get_along("time=mean", "phase")[Phidqh.symbol]

        return Phi_dqh_mean, Phi_wind

    # Inlined from Methods.Simulation.EEC.comp_joule_losses
    def comp_joule_losses(self, out_dict: dict, machine: Machine) -> dict:
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : EEC
            an EEC object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            a Machine object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )

    # Inlined from Methods.Simulation.EEC.comp_parameters
    def comp_parameters(self, *, machine: Machine):
        """Compute and set the parameter attributes of the EEC that are not set.

        Parameters
        ----------
        self : EEC
            an EEC object
        machine : Machine
            Machine of the equivalent circuit

        """

        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )

    # Inlined from Methods.Simulation.EEC.comp_R1
    def comp_R1(
        self,
        R1_ref: float | None = None,
        T_ref: float | None = None,
        *,
        machine: Machine,
    ) -> None:
        """Compute the stator phase resistance for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC
            an EEC object
        R1_ref : float
            reference resistance
        T_ref : float
            reference temperature
        machine : Machine
            Machine of the equivalent circuit

        """

        if R1_ref is None:
            # Compute at correct temperature
            R1_ref = machine.stator.comp_resistance_wind(T=self.Tsta)
        elif T_ref is None:
            # Assume that the reference match EEC temperature (should not happend)
            pass
        else:  # Adpat the temperature
            # Get stator conductor
            CondS = machine.stator.winding.conductor

            # Compute temperature effect on stator side
            Tfact1 = CondS.comp_temperature_effect(T_op=self.Tsta, T_ref=T_ref)
            R1_ref = R1_ref * Tfact1
        # Stator resistance
        self.R1 = R1_ref * self.Xkr_skinS

    # Inlined from Methods.Simulation.EEC.comp_skin_effect
    def comp_skin_effect(self, *, machine: Machine) -> None:
        """Compute the skin effect factors (update value in object)

        Parameters
        ----------
        self : EEC
            An EEC objects
        machine : Machine
            Machine of the equivalent circuit

        """

        assert self.OP is not None
        assert self.Tsta is not None
        assert self.Trot is not None
        CondS = machine.stator.winding.conductor
        felec = needed(self.OP, "OP").get_felec()

        # compute skin_effect on stator side
        self.Xkr_skinS = CondS.comp_skin_effect_resistance(
            freq=felec,
            T_op=self.Tsta,
            T_ref=20,
            winding=machine.stator.winding,
            lam=machine.stator,
        )

        self.Xke_skinS = CondS.comp_skin_effect_inductance(
            freq=felec,
            T_op=self.Tsta,
            T_ref=20,
            winding=machine.stator.winding,
            lam=machine.stator,
        )

    # Inlined from Methods.Simulation.EEC.solve
    def solve(self) -> dict:
        """Compute the parameters dict for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC
            an EEC object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )

    # Inlined from Methods.Simulation.EEC.solve_PWM
    def solve_PWM(
        self,
        output: Output,
        is_dqh_freq: bool = False,
        is_skin_effect_inductance: bool = False,
    ) -> DataFreq:
        """Get stator current harmonics due to PWM harmonics

        Parameters
        ----------
        self : EEC
            an EEC object
        output: Output
            An Output object
        is_dqh_freq: bool
            True to consider frequencies in dqh frame
        is_skin_effect_inductance : bool
            True to include skin effect on inductance

        Returns
        ------
        Is_PWM : DataFreq
            Stator current harmonics as DataFreq
        """
        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )

    # Inlined from Methods.Simulation.EEC.update_from_ref
    def update_from_ref(self, LUT_ref: Any, *, machine: Machine) -> None:
        """Compute and set the parameter attributes of the EEC from a reference LUT

        Parameters
        ----------
        self : EEC
            an EEC object
        LUT_ref : LUTdq
            a LUTdq object
        machine : Machine
            Machine of the equivalent circuit

        """

        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )
