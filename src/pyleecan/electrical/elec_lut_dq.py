from __future__ import annotations

from typing import TYPE_CHECKING, cast

import numpy as np
from pydantic import Field

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.lazy_modules import scipy_interpolate
from pyleecan._core.logger_context import get_logger
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.electrical import Electrical
from pyleecan.output.lut_dq import LUTdq
from pyleecan.output.out_loss import OutLoss
from pyleecan.output.out_loss_model import OutLossModel
from pyleecan.simulation.simulation import Simulation

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class ElecLUTdq(Electrical):
    """Electric module object for electrical equivalent circuit simulation

    Attributes
    ----------
    n_interp : int
        Number of points of the grid of the search of the operating point (refined around it), shared between d
        and q in proportion to the currents of the table
        Default: 10; Minimum: 1
    Urms_max : float or None
        Maximum rms phase voltage
        Unit: Vrms; Default: None; Minimum: 0
    Jrms_max : float or None
        Maximum rms current density in slot
        Unit: A/m2; Default: None; Minimum: 0
    Irms_max : float or None
        Maximum rms phase current
        Unit: A; Default: None; Minimum: 0
    load_rate : float
        Load rate between 0 (no-load) and 1 (full-load) for MTPA calculation
        Default: 1; Minimum: 0; Maximum: 1
    """

    n_interp: int = Field(default=10, ge=1)
    """Number of points of the grid of the search of the operating point (refined around it), shared between d
    and q in proportion to the currents of the table"""
    Urms_max: float | None = Field(
        default=None, ge=0, json_schema_extra={"unit": "Vrms"}
    )
    """Maximum rms phase voltage"""
    Jrms_max: float | None = Field(
        default=None, ge=0, json_schema_extra={"unit": "A/m2"}
    )
    """Maximum rms current density in slot"""
    Irms_max: float | None = Field(default=None, ge=0, json_schema_extra={"unit": "A"})
    """Maximum rms phase current"""
    load_rate: float = Field(default=1, ge=0, le=1)
    """Load rate between 0 (no-load) and 1 (full-load) for MTPA calculation"""

    def run(self, *, output: Output) -> None:
        """Run the ElecLUTdq module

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
        get_logger(self).info("Starting Electrical module")

        # Get output, machine and OP

        machine = output.simu.machine

        # Get winding resistance
        Rs = machine.stator.comp_resistance_wind(T=self.Tsta)

        # Account for skin effect
        if self.type_skin_effect > 0:
            # Calculate skin effect coefficient
            kr_skin = machine.stator.winding.conductor.comp_skin_effect_resistance(
                T_op=self.Tsta,
                freq=OP.get_felec(),
                winding=machine.stator.winding,
                lam=machine.stator,
            )
            Rs *= kr_skin
        else:
            kr_skin = 1

        # Maximum phase current
        if self.Irms_max is None:
            if self.Jrms_max is None:
                raise Exception("Irms_max and Jrms_max cannot be both None")
            # Calculate maximum current function of current density
            Swire = machine.stator.winding.conductor.comp_surface_active()
            Npcp = machine.stator.winding.Npcp
            self.Irms_max = self.Jrms_max * Swire * Npcp

        if self.LUT_enforced is None:
            raise FieldMissingError(
                "ElecLUTdq.LUT_enforced is not set: compute the look-up table with UseCaseLUTdq and give it"
            )
        LUT = cast("LUTdq", self.LUT_enforced)

        if OP.Pem_av_ref is not None or OP.Pem_av_in is not None:
            out_dict = self.solve_power(LUT, Rs, output=output)
        else:
            out_dict = self.solve_MTPA(LUT, Rs, output=output)

        # Store electrical quantities
        if "P_out" in out_dict:
            output.elec.P_out = out_dict["P_out"]
        if "P_in" in out_dict:
            output.elec.P_in = out_dict["P_in"]
        if "efficiency" in out_dict:
            OP.efficiency = out_dict["efficiency"]
        if "Tem_av" in out_dict:
            output.elec.Tem_av = out_dict["Tem_av"]

        # Store voltage and currents
        OP.Id_ref = out_dict["Id"]
        OP.Iq_ref = out_dict["Iq"]
        OP.Ud_ref = out_dict["Ud"]
        OP.Uq_ref = out_dict["Uq"]

        # Store EEC parameters
        output.elec.eec = EEC_PMSM(
            Phid=out_dict["Phid"],
            Phiq=out_dict["Phiq"],
            Phid_mag=out_dict["Phid_mag"],
            Phiq_mag=out_dict["Phiq_mag"],
            R1=Rs,
            Tsta=self.Tsta,
            Trot=self.Trot,
            type_skin_effect=self.type_skin_effect,
            Xkr_skinS=kr_skin,
        )
        if "Ld" in out_dict:
            output.elec.eec.Ld = out_dict["Ld"]
        if "Lq" in out_dict:
            output.elec.eec.Lq = out_dict["Lq"]

        if "Pjoule" in out_dict:
            output.elec.Pj_losses = out_dict["Pjoule"]

        if "Pstator" in out_dict:
            # Store losses
            output.loss = OutLoss(
                loss_dict={
                    name: OutLossModel(
                        name=name, scalar_value=out_dict[key], coeff_dict=None
                    )
                    for name, key in [
                        ("joule", "Pjoule"),
                        ("stator core", "Pstator"),
                        ("magnets", "Pmagnet"),
                        ("rotor core", "Protor"),
                        ("proximity", "Pprox"),
                    ]
                }
            )

        # Calculate slot current density
        output.elec.get_Jrms(output=output)

        # Calculate linear current density along airgap
        Irms = np.sqrt(OP.Id_ref**2 + OP.Iq_ref**2)
        Irms_slot = Irms * machine.stator.winding.Ntcoil / machine.stator.winding.Npcp
        slot_pitch = 2 * np.pi / machine.stator.get_Zs() * machine.stator.Rint
        output.elec.Arms = Irms_slot / slot_pitch

        if "Erms" in out_dict:
            # Store back-emf rms value
            output.elec.Erms = out_dict["Erms"]

        if "Tem_rip_pp" in out_dict:
            # Store torque ripple
            output.mag.Tem_rip_pp = out_dict["Tem_rip_pp"]
            output.mag.Tem_rip_norm = out_dict["Tem_rip_norm"]

    def solve_MTPA(
        self, LUT: LUTdq, Rs: float, simu: Simulation | None = None, *, output: Output
    ) -> dict:
        """Solve EEC using Maximum Torque Per Ampere strategy with respect to voltage and current constraints

        Parameters
        ----------
        self : ElecLUTdq
            a ElecLUTdq object
        LUT : LUTdq
            Calculated look-up table
        Rs: float
            Stator phase resistance [Ohm]
        simu : Simulation, optional
            Simulation holding the model
        output : Output
            Output of the simulation

        Returns
        ----------
        out_dict: dict
            Dict containing all output quantities

        """

        # Get output, machine and OP

        OP = output.elec.OP
        if OP is None:
            raise FieldMissingError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        machine = output.simu.machine

        # Maximum voltage
        Urms_max = self.Urms_max
        # Maximum current
        Irms_max = self.Irms_max
        # Electrical frequency
        felec = OP.get_felec()
        # Electrical pulsation
        ws = 2 * np.pi * felec
        # Stator winding number of phases
        qs = machine.stator.winding.qs
        # Number of pole pair
        p = machine.get_pole_pair_number()

        # iteration until convergence is reached, and max number of iterations on EEC
        delta_Tem = 1e10
        delta_Tem_max = 0.1
        Nmax = 20
        niter_Tem = 1
        Tem_max_old = 0
        Id_old = 0
        Id_min, Id_max, Iq_min, Iq_max, Nd, Nq = _search_grid(LUT, self.n_interp)

        # Check if there is a loss model
        # The base Simulation (a table reduced to its grid) has no loss model
        is_loss_model = getattr(LUT.simu, "loss", None) is not None

        while abs(delta_Tem) > delta_Tem_max and niter_Tem < Nmax:
            # Refine Id/Iq mesh
            Id_vect = np.linspace(Id_min, Id_max, Nd)
            Iq_vect = np.linspace(Iq_min, Iq_max, Nq)
            Id, Iq = np.meshgrid(Id_vect, Iq_vect)
            Id, Iq = Id.ravel(), Iq.ravel()

            # Calculate maximum current
            Imax_interp = np.sqrt(Id**2 + Iq**2)

            # Interpolate Phid/Phiq on the refined mesh
            Phid, Phiq = _interp_flux(LUT, Id, Iq)

            # Calculate voltage (Ud/Uq) for the refined mesh
            Ud = Rs * Id - Phiq * ws
            Uq = Rs * Iq + Phid * ws
            Umax_interp = np.sqrt(Ud**2 + Uq**2)

            # Calculate electromagnetic torque
            Tem_interp = qs * p * (Phid * Iq - Phiq * Id)

            # Set maximum voltage condition
            U_cond = Umax_interp <= Urms_max

            if is_loss_model:
                # Interpolate losses from LUT
                Ploss_dqh = _interp_losses(LUT, Id, Iq, N0=OP.get_N0())
                Ploss_ovl = np.sum(Ploss_dqh, axis=1)
                Ploss_dqh_wo_Joule = _interp_losses(
                    LUT,
                    Id,
                    Iq,
                    N0=OP.get_N0(),
                    exclude_models=["LossModelWinding"],
                )
                # The input power must cover electrical power + additional losses
                P_in = qs * (Ud * Id + Uq * Iq) + np.sum(Ploss_dqh_wo_Joule, axis=1)
            else:
                # Only consider stator Joule losses
                Ploss_ovl = qs * Rs * (Id**2 + Iq**2)
                # The input power must cover electrical power + Joule losses
                P_in = qs * (Ud * Id + Uq * Iq)

            # The output power is the input power minus all losses
            P_out = P_in - Ploss_ovl

            if self.load_rate == 0:
                # Finding indices of operating points satisfying voltage constraint for no torque production
                i0 = np.logical_and(U_cond, Iq == 0)

                # Finding index of operating point for lowest current
                imin = np.argmin(np.abs(Imax_interp[i0]))

                # Transform target from reaching torque to reach minimum Id
                delta_Tem = Id[i0][imin] - Id_old

            else:
                # Set maximum current condition
                I_cond = Imax_interp <= Irms_max

                # Finding indices of operating points satisfying voltage and current constraints
                i0 = np.logical_and(U_cond, I_cond)

                # Finding index of operating point giving maximum positive torque among feasible operating points
                imin = np.argmax(Tem_interp[i0])

                # Maximum torque achieved for N0
                Tem_max = Tem_interp[i0][imin]

                if self.load_rate < 1:
                    # Finding indices of operating points satisfying maximum voltage and torque level
                    i0 = np.logical_and(U_cond, Tem_interp >= self.load_rate * Tem_max)

                    # Finding index of operating points with lowest current among feasible operating points
                    imin = np.argmin(Imax_interp[i0])

                    # Check torque difference
                    delta_Tem = np.abs(self.load_rate * Tem_max - Tem_interp[i0][imin])

                else:
                    # Check if maximum torque changes depending on Id/Iq discretization
                    delta_Tem = Tem_max - Tem_max_old
                    Tem_max_old = Tem_max

            if abs(delta_Tem) > delta_Tem_max:
                # Zoom in Id / Iq grid to achieve better accuracy on output values
                jd = np.where(Id_vect == Id[i0][imin])[0][0]
                jq = np.where(Iq_vect == Iq[i0][imin])[0][0]

                jd_min = max([jd - 1, 0])
                jd_max = min([jd + 1, Nd - 1])
                jq_min = max([jq - 1, 0])
                jq_max = min([jq + 1, Nq - 1])

                Id_min = Id_vect[jd_min]
                Id_max = Id_vect[jd_max]
                Iq_min = Iq_vect[jq_min]
                Iq_max = Iq_vect[jq_max]

            niter_Tem = niter_Tem + 1

        # Launch warnings
        if Umax_interp[i0][imin] > Urms_max:
            get_logger(self).warning("Voltage constraint cannot be reached")

        if Imax_interp[i0][imin] > Irms_max:
            get_logger(self).warning("Current constraint cannot be reached")

        out_dict = {}

        # Calculate efficiency
        out_dict["P_in"] = P_in[i0][imin]
        out_dict["P_out"] = P_out[i0][imin]
        eff = out_dict["P_out"] / out_dict["P_in"]
        out_dict["efficiency"] = eff if eff > 0 else 0
        # out_dict["efficiency"] = out_dict["P_out"] / out_dict["P_in"]

        # Calculate torque from output power
        out_dict["Tem_av"] = Tem_interp[i0][imin]

        # Store voltage and currents
        out_dict["Id"] = Id[i0][imin]
        out_dict["Iq"] = Iq[i0][imin]
        out_dict["Ud"] = Ud[i0][imin]
        out_dict["Uq"] = Uq[i0][imin]

        # Store dq fluxes
        out_dict["Phid"] = Phid[i0][imin]
        out_dict["Phiq"] = Phiq[i0][imin]

        # Calculate flux linkage and back-emf
        Phidqh_mag = LUT.get_Phi_dqh_mag_mean()
        if Phidqh_mag is None:
            raise ValueError(
                "The look-up table has no open-circuit simulation (Id=Iq=0): the flux of the"
                " magnets is not known"
            )
        out_dict["Phid_mag"] = Phidqh_mag[0]
        out_dict["Phiq_mag"] = Phidqh_mag[1]
        out_dict["Erms"] = ws * Phidqh_mag[0]

        # Calculate inductances
        if Id[i0][imin] != 0:
            out_dict["Ld"] = (Phid[i0][imin] - out_dict["Phid_mag"]) / Id[i0][imin]
        if Iq[i0][imin] != 0:
            out_dict["Lq"] = Phiq[i0][imin] / Iq[i0][imin]

        # Calculate torque ripple
        if LUT.Tem_rip_pp is not None:
            Tem_rip_pp = LUT.interp("Tem_rip_pp", Id[i0][imin], Iq[i0][imin])
            out_dict["Tem_rip_pp"] = float(Tem_rip_pp)
            if out_dict["Tem_av"] == 0:
                out_dict["Tem_rip_norm"] = 0
            else:
                out_dict["Tem_rip_norm"] = np.abs(Tem_rip_pp / out_dict["Tem_av"])

        return out_dict

    def solve_power(
        self, LUT: LUTdq, Rs: float, simu: Simulation | None = None, *, output: Output
    ) -> dict:
        """Solve EEC to achieve given input / output power with respect to voltage and current constraints

        Parameters
        ----------
        self : ElecLUTdq
            a ElecLUTdq object
        LUT : LUTdq
            Calculated look-up table
        Rs: float
            Stator phase resistance [Ohm]
        simu : Simulation, optional
            Simulation holding the model
        output : Output
            Output of the simulation

        Returns
        ----------
        out_dict: dict
            Dict containing all output quantities

        """

        # Get output, machine and OP

        OP = output.elec.OP
        if OP is None:
            raise FieldMissingError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        machine = output.simu.machine

        # Maximum voltage
        Urms_max = self.Urms_max
        # Maximum current
        Irms_max = self.Irms_max
        # Electrical frequency
        felec = OP.get_felec()
        # Electrical pulsation
        ws = 2 * np.pi * felec
        # Stator winding number of phases
        qs = machine.stator.winding.qs

        # Check if there is a loss model
        # The base Simulation (a table reduced to its grid) has no loss model
        is_loss_model = getattr(LUT.simu, "loss", None) is not None

        # iteration until convergence is reached, and max number of iterations on EEC
        delta_Pem = 1e10
        delta_Pem_max = 0.1
        Nmax = 20
        niter_Pem = 1
        Id_min, Id_max, Iq_min, Iq_max, Nd, Nq = _search_grid(LUT, self.n_interp)
        while abs(delta_Pem) > delta_Pem_max and niter_Pem < Nmax:
            # Refine Id/Iq mesh
            Id_vect = np.linspace(Id_min, Id_max, Nd)
            Iq_vect = np.linspace(Iq_min, Iq_max, Nq)
            Id, Iq = np.meshgrid(Id_vect, Iq_vect)
            Id, Iq = Id.ravel(), Iq.ravel()

            # Calculate maximum current
            Imax_interp = np.sqrt(Id**2 + Iq**2)

            # Interpolate Phid/Phiq on the refined mesh
            Phid, Phiq = _interp_flux(LUT, Id, Iq)

            # Calculate voltage (Ud/Uq) for the refined mesh
            Ud = Rs * Id - Phiq * ws
            Uq = Rs * Iq + Phid * ws
            Umax_interp = np.sqrt(Ud**2 + Uq**2)

            if is_loss_model:
                # Interpolate losses from LUT:
                # - 1st column : Joule losses
                # - 2nd column : stator core losses
                # - 3rd column : magnet losses
                # - 4th column : rotor core losses
                # - 5th column : proximity losses
                Ploss_dqh = _interp_losses(LUT, Id, Iq, N0=OP.get_N0())
                Ploss_ovl = np.sum(Ploss_dqh, axis=1)
            else:
                # Only consider stator Joule losses
                Ploss_ovl = qs * Rs * (Id**2 + Iq**2)

            if is_loss_model:
                # The input power must cover electrical power + additional losses
                P_in = qs * (Ud * Id + Uq * Iq) + np.sum(Ploss_dqh[:, 1:], axis=1)
            else:
                # The input power must cover electrical power + Joule losses
                P_in = qs * (Ud * Id + Uq * Iq)

            # The output power is the input power minus all losses
            P_out = P_in - Ploss_ovl

            # Set input/ouput power condition
            if OP.Pem_av_in is None:
                P_cond = P_out >= OP.Pem_av_ref
            else:
                P_cond = P_in >= OP.Pem_av_in

            # Set maximum voltage condition
            U_cond = Umax_interp <= Urms_max

            # Set maximum current condition
            I_cond = Imax_interp <= Irms_max

            # Finding indices of operating points satisfying voltage, current and power conditions
            i0 = U_cond & I_cond & P_cond

            if np.any(i0):
                # Finding index of operating point with lowest losses among feasible operating points
                imin = np.argmin(Ploss_ovl[i0])

                # Get error between calculated and requested powers
                if OP.Pem_av_in is None:
                    delta_Pem = P_out[i0][imin] - OP.Pem_av_ref
                else:
                    delta_Pem = P_in[i0][imin] - OP.Pem_av_in

                if abs(delta_Pem) > delta_Pem_max:
                    # Zoom in Id / Iq grid to achieve better accuracy on output values
                    jd = np.where(Id_vect == Id[i0][imin])[0][0]
                    jq = np.where(Iq_vect == Iq[i0][imin])[0][0]

                    jd_min = max([jd - 1, 0])
                    jd_max = min([jd + 1, Nd - 1])
                    jq_min = max([jq - 1, 0])
                    jq_max = min([jq + 1, Nq - 1])

                    Id_min = Id_vect[jd_min]
                    Id_max = Id_vect[jd_max]
                    Iq_min = Iq_vect[jq_min]
                    Iq_max = Iq_vect[jq_max]

                niter_Pem = niter_Pem + 1

            else:
                # Find strategy to get closest to requested power although violating voltage / current constraints
                i1 = np.logical_and(P_cond, U_cond)
                i2 = np.logical_and(P_cond, I_cond)

                if np.any(i1):
                    # Only consider requested power and voltage constraint
                    i0 = i1
                elif np.any(i2):
                    # Only consider requested power and current constraint
                    i0 = i2
                else:
                    # Only consider requested power
                    i0 = P_cond

                if np.any(i0):
                    # Find indices of operating points that reaches power
                    if OP.Pem_av_in is None:
                        P_min = np.min(P_out[i0])
                        P_cond = P_out == P_min
                    else:
                        P_min = np.min(P_in[i0])
                        P_cond = P_out == P_min

                    if np.where(P_cond)[0].size == 1:
                        # Take the only point that reaches requested power
                        imin = 0
                    else:
                        # Take the operating point that minimizes voltage
                        imin = np.argmin(Umax_interp[i0])

                    # Get error between calculated and requested powers
                    if OP.Pem_av_in is None:
                        delta_Pem = P_out[i0][imin] - OP.Pem_av_ref
                    else:
                        delta_Pem = P_in[i0][imin] - OP.Pem_av_in

                    if abs(delta_Pem) > delta_Pem_max:
                        # Zoom in Id / Iq grid to achieve better accuracy on output values
                        jd = np.where(Id_vect == Id[i0][imin])[0][0]
                        jq = np.where(Iq_vect == Iq[i0][imin])[0][0]

                        jd_min = max([jd - 1, 0])
                        jd_max = min([jd + 1, Nd - 1])
                        jq_min = max([jq - 1, 0])
                        jq_max = min([jq + 1, Nq - 1])

                        Id_min = Id_vect[jd_min]
                        Id_max = Id_vect[jd_max]
                        Iq_min = Iq_vect[jq_min]
                        Iq_max = Iq_vect[jq_max]

                    niter_Pem = niter_Pem + 1

                else:
                    # Find operating point that get closest to requested power
                    if OP.Pem_av_in is None:
                        P_max = np.max(P_out)
                        i0 = P_out == P_max
                    else:
                        P_max = np.max(P_in)
                        i0 = P_out == P_max

                    if np.where(i0)[0].size == 1:
                        # Take the closest point to requested power
                        imin = 0
                    else:
                        # Take the operating point that minimizes voltage
                        imin = np.argmin(Umax_interp[i0])

                    # Stop loop
                    delta_Pem = delta_Pem_max

        # Launch warnings
        if OP.Pem_av_in is None and P_out[i0][imin] < OP.Pem_av_ref:
            get_logger(self).warning(
                "Output power cannot be reached within current and voltage constraints, taking maximum feasible power"
            )

        elif OP.Pem_av_in is not None and P_in[i0][imin] < OP.Pem_av_in:
            get_logger(self).warning(
                "Input power cannot be reached within current and voltage constraints, taking maximum feasible power"
            )

        if Umax_interp[i0][imin] > Urms_max:
            get_logger(self).warning("Voltage constraint cannot be reached")

        if Imax_interp[i0][imin] > Irms_max:
            get_logger(self).warning("Current constraint cannot be reached")

        out_dict = {}
        out_dict["P_in"] = P_in[i0][imin]
        out_dict["P_out"] = P_out[i0][imin]
        out_dict["efficiency"] = out_dict["P_out"] / out_dict["P_in"]
        if getattr(output.simu.input, "is_generator"):
            # Calculate torque from input power
            out_dict["Tem_av"] = out_dict["P_in"] / (2 * np.pi * OP.get_N0() / 60)
        else:
            # Calculate torque from output power
            out_dict["Tem_av"] = out_dict["P_out"] / (2 * np.pi * OP.get_N0() / 60)

        # Store voltage and currents
        out_dict["Id"] = Id[i0][imin]
        out_dict["Iq"] = Iq[i0][imin]
        out_dict["Ud"] = Ud[i0][imin]
        out_dict["Uq"] = Uq[i0][imin]

        # Store dq fluxes
        out_dict["Phid"] = Phid[i0][imin]
        out_dict["Phiq"] = Phiq[i0][imin]

        # Calculate flux linkage and back-emf
        Phidqh_mag = LUT.get_Phi_dqh_mag_mean()
        if Phidqh_mag is None:
            raise ValueError(
                "The look-up table has no open-circuit simulation (Id=Iq=0): the flux of the"
                " magnets is not known"
            )
        out_dict["Phid_mag"] = Phidqh_mag[0]
        out_dict["Phiq_mag"] = Phidqh_mag[1]
        out_dict["Erms"] = ws * Phidqh_mag[0]

        if is_loss_model:
            # Store losses
            out_dict["Pjoule"] = Ploss_dqh[i0, 0][imin]
            out_dict["Pstator"] = Ploss_dqh[i0, 1][imin]
            out_dict["Pmagnet"] = Ploss_dqh[i0, 2][imin]
            out_dict["Protor"] = Ploss_dqh[i0, 3][imin]
            out_dict["Pprox"] = Ploss_dqh[i0, 4][imin]
        else:
            out_dict["Pjoule"] = Ploss_ovl[i0][imin]

        # Calculate inductances
        if Id[i0][imin] != 0:
            out_dict["Ld"] = (Phid[i0][imin] - out_dict["Phid_mag"]) / Id[i0][imin]
        if Iq[i0][imin] != 0:
            out_dict["Lq"] = Phiq[i0][imin] / Iq[i0][imin]

        # Calculate torque ripple
        if LUT.Tem_rip_pp is not None:
            Tem_rip_pp = LUT.interp("Tem_rip_pp", Id[i0][imin], Iq[i0][imin])
            out_dict["Tem_rip_pp"] = float(Tem_rip_pp)
            if out_dict["Tem_av"] == 0:
                out_dict["Tem_rip_norm"] = 0
            else:
                out_dict["Tem_rip_norm"] = np.abs(Tem_rip_pp / out_dict["Tem_av"])

        return out_dict


def _interp_flux(
    LUT: LUTdq, Id: np.ndarray, Iq: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Flux linkages of the grid of the table at (Id, Iq); an error out of the grid"""
    Phid = np.atleast_1d(LUT.interp("phid", Id, Iq))
    Phiq = np.atleast_1d(LUT.interp("phiq", Id, Iq))
    assert LUT.Id is not None and LUT.Iq is not None  # Computed by interp
    if np.any(np.isnan(Phid)) or np.any(np.isnan(Phiq)):
        raise ValueError(
            "Currents out of the grid of the look-up table: Id in"
            f" [{np.min(LUT.Id)}, {np.max(LUT.Id)}], Iq in [{np.min(LUT.Iq)}, {np.max(LUT.Iq)}]"
        )
    return Phid, Phiq


def _interp_losses(
    LUT: LUTdq,
    Id: np.ndarray,
    Iq: np.ndarray,
    N0: float,
    exclude_models: list[str] = [],
) -> np.ndarray:
    """Losses of the simulations of the table at the speed N0, interpolated on its grid at (Id, Iq) (N, 5):
    joule, stator core, magnets, rotor core, proximity (meant for LossFEA, its model names)"""
    name_list = ["joule", "stator core", "magnets", "rotor core", "proximity"]
    if len(LUT.output_list) == 0:
        raise ValueError(
            "The look-up table has no simulation output: the losses need them (is_keep_all_output)"
        )
    loss_dict = LUT.get_output(0).loss.loss_dict
    missing = [name for name in name_list if name not in loss_dict]
    if missing:
        raise ValueError(
            f"The losses {', '.join(missing)} are missing in the look-up table: {', '.join(loss_dict)}"
        )
    felec = N0 / 60 * LUT.simu.machine.get_pole_pair_number()
    Ploss_OP = np.zeros((len(LUT.output_list), len(name_list)))
    for ii in range(len(LUT.output_list)):
        for kk, name in enumerate(name_list):
            loss = LUT.get_output(ii).loss.loss_dict[name]
            if loss.loss_model not in exclude_models:
                Ploss_OP[ii, kk] = loss.get_loss_scalar(felec)
    if LUT.Id is None or LUT.Iq is None:
        LUT.comp_grid()
    assert LUT.Id is not None and LUT.Iq is not None  # Set by comp_grid
    interpolant = scipy_interpolate.RegularGridInterpolator(
        (LUT.Id, LUT.Iq),
        LUT.get_grid_values(Ploss_OP),
        method="linear",
        bounds_error=False,
    )
    return np.atleast_2d(interpolant((Id, Iq)))


def _search_grid(
    LUT: LUTdq, n_interp: int
) -> tuple[float, float, float, float, int, int]:
    """Bounds of the currents of the table and numbers of currents of the search grid along d and q (n_interp shared
    in proportion to the currents of the table, the grid computed if needed)"""
    if LUT.Id is None or LUT.Iq is None:
        LUT.comp_grid()
    assert LUT.Id is not None and LUT.Iq is not None  # Set by comp_grid
    n_Id, n_Iq = LUT.Id.size, LUT.Iq.size
    Nd = n_Id if n_Id == 1 else max(2, int(n_Id * n_interp / (n_Id + n_Iq)))
    Nq = n_Iq if n_Iq == 1 else max(2, int(n_Iq * n_interp / (n_Id + n_Iq)))
    return (
        float(LUT.Id.min()),
        float(LUT.Id.max()),
        float(LUT.Iq.min()),
        float(LUT.Iq.max()),
        Nd,
        Nq,
    )
