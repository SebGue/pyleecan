"""Look-up table on a grid of dq currents."""

from __future__ import annotations

from typing import Any, ClassVar

import numpy as np
from pydantic import Field

from pyleecan._core.lazy_modules import scipy_interpolate
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.electrical import Electrical
from pyleecan.output.lut import LUT
from pyleecan.scidatatool.data_nd import DataND


class LUTdq(LUT):
    """Look-up table on a grid of dq currents: the simulations of its operating points, and the grid reduced from
    them (flux linkages, inductances, torque), on which the values are interpolated

    The operating points are a rectangular grid of (Id, Iq) (``UseCaseLUTdq``). The grid is computed from the
    simulations when it is first needed (``comp_grid``); a table may hold the grid only, without the outputs of its
    simulations.

    Attributes
    ----------
    Phi_dqh_mean : ndarray or None
        RMS stator winding flux table in dqh frame (including magnets and currents given by I_dqh)
        Unit: Wbrms; Default: None
    Phi_dqh_mag : DataND or None
        RMS stator winding flux linkage spectrum in dqh frame including harmonics (only magnets)
        Unit: Wbrms; Default: None
    Id : ndarray or None
        d-axis RMS currents of the grid, increasing (Nd,)
        Unit: Arms; Default: None
    Iq : ndarray or None
        q-axis RMS currents of the grid, increasing (Nq,)
        Unit: Arms; Default: None
    phid : ndarray or None
        d-axis flux linkage, magnets included (Nd, Nq)
        Unit: Wbrms; Default: None
    phiq : ndarray or None
        q-axis flux linkage (Nd, Nq)
        Unit: Wbrms; Default: None
    phidm : float or None
        d-axis flux linkage of the magnets (open circuit)
        Unit: Wbrms; Default: None
    Lds : ndarray or None
        d-axis secant inductance, (phid - phidm) / Id (Nd, Nq)
        Unit: H; Default: None
    Lqs : ndarray or None
        q-axis secant inductance, phiq / Iq (Nd, Nq)
        Unit: H; Default: None
    Ldi : ndarray or None
        d-axis incremental inductance, d(phid) / d(Id) (Nd, Nq)
        Unit: H; Default: None
    Lqi : ndarray or None
        q-axis incremental inductance, d(phiq) / d(Iq) (Nd, Nq)
        Unit: H; Default: None
    Tem_av : ndarray or None
        Average electromagnetic torque (Nd, Nq)
        Unit: N.m; Default: None
    Tem_rip_pp : ndarray or None
        Peak to peak torque ripple (Nd, Nq)
        Unit: N.m; Default: None
    """

    GRID_QUANTITIES: ClassVar[tuple[str, ...]] = (
        "phid",
        "phiq",
        "Lds",
        "Lqs",
        "Ldi",
        "Lqi",
        "Tem_av",
        "Tem_rip_pp",
    )
    """Quantities given on the grid (``interp``)"""

    Phi_dqh_mean: NDArray | None = Field(
        default=None, json_schema_extra={"unit": "Wbrms"}
    )
    """RMS stator winding flux table in dqh frame (including magnets and currents given by I_dqh)"""
    Phi_dqh_mag: DataND | None = Field(
        default=None, json_schema_extra={"unit": "Wbrms"}
    )
    """RMS stator winding flux linkage spectrum in dqh frame including harmonics (only magnets)"""
    Id: NDArray | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """d-axis RMS currents of the grid, increasing (Nd,)"""
    Iq: NDArray | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """q-axis RMS currents of the grid, increasing (Nq,)"""
    phid: NDArray | None = Field(default=None, json_schema_extra={"unit": "Wbrms"})
    """d-axis flux linkage, magnets included (Nd, Nq)"""
    phiq: NDArray | None = Field(default=None, json_schema_extra={"unit": "Wbrms"})
    """q-axis flux linkage (Nd, Nq)"""
    phidm: float | None = Field(default=None, json_schema_extra={"unit": "Wbrms"})
    """d-axis flux linkage of the magnets (open circuit)"""
    Lds: NDArray | None = Field(default=None, json_schema_extra={"unit": "H"})
    """d-axis secant inductance, (phid - phidm) / Id (Nd, Nq)"""
    Lqs: NDArray | None = Field(default=None, json_schema_extra={"unit": "H"})
    """q-axis secant inductance, phiq / Iq (Nd, Nq)"""
    Ldi: NDArray | None = Field(default=None, json_schema_extra={"unit": "H"})
    """d-axis incremental inductance, d(phid) / d(Id) (Nd, Nq)"""
    Lqi: NDArray | None = Field(default=None, json_schema_extra={"unit": "H"})
    """q-axis incremental inductance, d(phiq) / d(Iq) (Nd, Nq)"""
    Tem_av: NDArray | None = Field(default=None, json_schema_extra={"unit": "N.m"})
    """Average electromagnetic torque (Nd, Nq)"""
    Tem_rip_pp: NDArray | None = Field(default=None, json_schema_extra={"unit": "N.m"})
    """Peak to peak torque ripple (Nd, Nq)"""

    def _get_OP_values(self, name: str) -> np.ndarray | None:
        """Values of a quantity of the magnetic outputs for each operating point: its data keeper, or the outputs
        of the simulations (None when they do not have it)"""
        N_OP = self.get_OP_array("Id").shape[0]
        keeper = self.xoutput_dict.get(name)
        if keeper is not None and len(keeper.result) == N_OP:
            return np.array(keeper.result, dtype=float)
        if len(self.output_list) != N_OP:
            return None
        values = [getattr(self.get_output(ii).mag, name) for ii in range(N_OP)]
        if any(value is None for value in values):
            return None
        return np.array(values, dtype=float)

    def comp_grid(self) -> None:
        """Compute the grid from the simulations of the table: flux linkages, secant and incremental inductances,
        torque

        Parameters
        ----------
        self : LUTdq
            a LUTdq object with the outputs of its simulations
        """
        if len(self.output_list) == 0 and self.Phi_dqh_mean is None:
            raise ValueError(
                "The look-up table has no grid and no simulation output: run its simulation first (keep the"
                " outputs: is_keep_all_output)"
            )
        OP_matrix = self.get_OP_array("N0", "Id", "Iq")
        grid = _Grid(OP_matrix[:, 1], OP_matrix[:, 2])

        Phi_dqh_mag_mean = self.get_Phi_dqh_mag_mean()
        if Phi_dqh_mag_mean is None:
            raise ValueError(
                "The look-up table has no open-circuit simulation (Id=Iq=0): the flux of the"
                " magnets is not known"
            )
        phidm = float(Phi_dqh_mag_mean[0])
        Phi_dqh_mean = self.get_Phi_dqh_mean()
        phid = grid.values(Phi_dqh_mean[:, 0])
        phiq = grid.values(Phi_dqh_mean[:, 1])

        values = self._get_OP_values("Tem_av")
        Tem_av = None if values is None else grid.values(values)
        values = self._get_OP_values("Tem_rip_pp")
        Tem_rip_pp = None if values is None else grid.values(values)

        self.Id, self.Iq, self.phidm = grid.Id, grid.Iq, phidm
        self.phid, self.phiq = phid, phiq
        self.Tem_av, self.Tem_rip_pp = Tem_av, Tem_rip_pp
        # Secant inductances (at a zero current: the value of the neighbouring currents)
        self.Lds = _secant(phid - phidm, grid.Id, axis=0)
        self.Lqs = _secant(phiq, grid.Iq, axis=1)
        # Incremental inductances, by finite differences (a single current: the secant one)
        self.Ldi = _gradient(phid - phidm, grid.Id, axis=0, secant=self.Lds)
        self.Lqi = _gradient(phiq, grid.Iq, axis=1, secant=self.Lqs)

    def comp_MTPA(
        self,
        *,
        N0: float,
        Rs: float,
        Urms_max: float,
        Irms_max: float,
        load_rate: float = 1,
        n_interp: int = 10,
    ) -> dict:
        """Operating point of Maximum Torque Per Ampere at a speed, within the voltage and current limits: the
        torque of the load rate (1: the maximum torque; 0: no torque, at the lowest current), searched on a grid of
        currents refined around it, the flux linkages (and the losses of the simulations) interpolated on the grid
        of the table

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        N0 : float
            Speed [rpm]
        Rs : float
            Stator phase resistance [Ohm] (not in the table: computed by the electrical model)
        Urms_max : float
            Maximum RMS phase voltage [Vrms]
        Irms_max : float
            Maximum RMS phase current [Arms]
        load_rate : float
            Torque asked, as a fraction of the maximum torque at N0 (0 to 1)
        n_interp : int
            Number of points of the search grid, shared between d and q in proportion to the currents of the table

        Returns
        -------
        out_dict : dict
            Currents, voltages, flux linkages, torque, powers and efficiency of the operating point
        """
        machine = self.simu.machine
        # Stator winding number of phases
        qs = machine.stator.winding.qs
        # Number of pole pair
        p = machine.get_pole_pair_number()
        # Electrical pulsation
        ws = 2 * np.pi * N0 / 60 * p

        # iteration until convergence is reached, and max number of iterations on EEC
        delta_Tem = 1e10
        delta_Tem_max = 0.1
        Nmax = 20
        niter_Tem = 1
        Tem_max_old = 0
        Id_old = 0
        Id_min, Id_max, Iq_min, Iq_max, Nd, Nq = _search_grid(self, n_interp)

        # Check if there is a loss model
        # The base Simulation (a table reduced to its grid) has no loss model
        is_loss_model = getattr(self.simu, "loss", None) is not None

        while abs(delta_Tem) > delta_Tem_max and niter_Tem < Nmax:
            # Refine Id/Iq mesh
            Id_vect = np.linspace(Id_min, Id_max, Nd)
            Iq_vect = np.linspace(Iq_min, Iq_max, Nq)
            Id, Iq = np.meshgrid(Id_vect, Iq_vect)
            Id, Iq = Id.ravel(), Iq.ravel()

            # Calculate maximum current
            Imax_interp = np.sqrt(Id**2 + Iq**2)

            # Interpolate Phid/Phiq on the refined mesh
            Phid, Phiq = _interp_flux(self, Id, Iq)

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
                Ploss_dqh = _interp_losses(self, Id, Iq, N0=N0)
                Ploss_ovl = np.sum(Ploss_dqh, axis=1)
                Ploss_dqh_wo_Joule = _interp_losses(
                    self,
                    Id,
                    Iq,
                    N0=N0,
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

            if load_rate == 0:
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

                if load_rate < 1:
                    # Finding indices of operating points satisfying maximum voltage and torque level
                    i0 = np.logical_and(U_cond, Tem_interp >= load_rate * Tem_max)

                    # Finding index of operating points with lowest current among feasible operating points
                    imin = np.argmin(Imax_interp[i0])

                    # Check torque difference
                    delta_Tem = np.abs(load_rate * Tem_max - Tem_interp[i0][imin])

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
        Phidqh_mag = self.get_Phi_dqh_mag_mean()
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
        if self.Tem_rip_pp is not None:
            Tem_rip_pp = self.interp("Tem_rip_pp", Id[i0][imin], Iq[i0][imin])
            out_dict["Tem_rip_pp"] = float(Tem_rip_pp)
            if out_dict["Tem_av"] == 0:
                out_dict["Tem_rip_norm"] = 0
            else:
                out_dict["Tem_rip_norm"] = np.abs(Tem_rip_pp / out_dict["Tem_av"])

        return out_dict

    def comp_power(
        self,
        *,
        N0: float,
        Rs: float,
        Urms_max: float,
        Irms_max: float,
        Pem_av_ref: float | None = None,
        Pem_av_in: float | None = None,
        is_generator: bool = False,
        n_interp: int = 10,
    ) -> dict:
        """Operating point of a given output (or input) power at a speed with the lowest losses, within the voltage
        and current limits (else the closest one), searched on a grid of currents refined around it, the flux
        linkages (and the losses of the simulations) interpolated on the grid of the table

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        N0 : float
            Speed [rpm]
        Rs : float
            Stator phase resistance [Ohm] (not in the table: computed by the electrical model)
        Urms_max : float
            Maximum RMS phase voltage [Vrms]
        Irms_max : float
            Maximum RMS phase current [Arms]
        Pem_av_ref : float or None
            Output power asked [W] (when Pem_av_in is None)
        Pem_av_in : float or None
            Input power asked [W]
        is_generator : bool
            True for a generator: the torque from the input power, else from the output power
        n_interp : int
            Number of points of the search grid, shared between d and q in proportion to the currents of the table

        Returns
        -------
        out_dict : dict
            Currents, voltages, flux linkages, torque, powers, efficiency and losses of the operating point
        """
        if Pem_av_ref is None and Pem_av_in is None:
            raise ValueError(
                "Give the power asked: Pem_av_ref (output) or Pem_av_in (input)"
            )
        machine = self.simu.machine
        # Stator winding number of phases
        qs = machine.stator.winding.qs
        # Electrical pulsation
        ws = 2 * np.pi * N0 / 60 * machine.get_pole_pair_number()

        # Check if there is a loss model
        # The base Simulation (a table reduced to its grid) has no loss model
        is_loss_model = getattr(self.simu, "loss", None) is not None

        # iteration until convergence is reached, and max number of iterations on EEC
        delta_Pem = 1e10
        delta_Pem_max = 0.1
        Nmax = 20
        niter_Pem = 1
        Id_min, Id_max, Iq_min, Iq_max, Nd, Nq = _search_grid(self, n_interp)
        while abs(delta_Pem) > delta_Pem_max and niter_Pem < Nmax:
            # Refine Id/Iq mesh
            Id_vect = np.linspace(Id_min, Id_max, Nd)
            Iq_vect = np.linspace(Iq_min, Iq_max, Nq)
            Id, Iq = np.meshgrid(Id_vect, Iq_vect)
            Id, Iq = Id.ravel(), Iq.ravel()

            # Calculate maximum current
            Imax_interp = np.sqrt(Id**2 + Iq**2)

            # Interpolate Phid/Phiq on the refined mesh
            Phid, Phiq = _interp_flux(self, Id, Iq)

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
                Ploss_dqh = _interp_losses(self, Id, Iq, N0=N0)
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
            if Pem_av_in is None:
                P_cond = P_out >= Pem_av_ref
            else:
                P_cond = P_in >= Pem_av_in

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
                if Pem_av_in is None:
                    delta_Pem = P_out[i0][imin] - Pem_av_ref
                else:
                    delta_Pem = P_in[i0][imin] - Pem_av_in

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
                    if Pem_av_in is None:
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
                    if Pem_av_in is None:
                        delta_Pem = P_out[i0][imin] - Pem_av_ref
                    else:
                        delta_Pem = P_in[i0][imin] - Pem_av_in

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
                    if Pem_av_in is None:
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
        if Pem_av_in is None and P_out[i0][imin] < Pem_av_ref:
            get_logger(self).warning(
                "Output power cannot be reached within current and voltage constraints, taking maximum feasible power"
            )

        elif Pem_av_in is not None and P_in[i0][imin] < Pem_av_in:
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
        if is_generator:
            # Calculate torque from input power
            out_dict["Tem_av"] = out_dict["P_in"] / (2 * np.pi * N0 / 60)
        else:
            # Calculate torque from output power
            out_dict["Tem_av"] = out_dict["P_out"] / (2 * np.pi * N0 / 60)

        # Store voltage and currents
        out_dict["Id"] = Id[i0][imin]
        out_dict["Iq"] = Iq[i0][imin]
        out_dict["Ud"] = Ud[i0][imin]
        out_dict["Uq"] = Uq[i0][imin]

        # Store dq fluxes
        out_dict["Phid"] = Phid[i0][imin]
        out_dict["Phiq"] = Phiq[i0][imin]

        # Calculate flux linkage and back-emf
        Phidqh_mag = self.get_Phi_dqh_mag_mean()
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
        if self.Tem_rip_pp is not None:
            Tem_rip_pp = self.interp("Tem_rip_pp", Id[i0][imin], Iq[i0][imin])
            out_dict["Tem_rip_pp"] = float(Tem_rip_pp)
            if out_dict["Tem_av"] == 0:
                out_dict["Tem_rip_norm"] = 0
            else:
                out_dict["Tem_rip_norm"] = np.abs(Tem_rip_pp / out_dict["Tem_av"])

        return out_dict

    def get_grid(self) -> LUTdq:
        """The table reduced to its grid, without the outputs of its simulations (computed first if needed)

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        -------
        grid : LUTdq
            Look-up table with the simulation and the grid only
        """
        if self.Id is None:
            self.comp_grid()
        names = ("Id", "Iq", "phidm") + self.GRID_QUANTITIES
        return LUTdq(
            simu=self.simu.model_copy(deep=True),
            **{name: getattr(self, name) for name in names},
        )

    def get_grid_values(self, values_OP: np.ndarray) -> np.ndarray:
        """Values of the operating points of the table put on its grid, to interpolate them as the quantities of the
        grid

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        values_OP : ndarray
            Values of the operating points, in the order of the simulations (N_OP, ...)

        Returns
        -------
        values : ndarray
            Values on the grid (Nd, Nq, ...), on the currents ``Id`` and ``Iq`` of the grid
        """
        OP_matrix = self.get_OP_array("N0", "Id", "Iq")
        return _Grid(OP_matrix[:, 1], OP_matrix[:, 2]).values(values_OP)

    def get_index_open_circuit(self) -> int | None:
        """Get index of open circuit point in output list

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        -------
        index : int or None
            Index of open circuit point in output list (None: no Id=Iq=0 point)

        """

        # Find Id=Iq=0
        OP_list = self.get_OP_array("Id", "Iq").tolist()
        if [0, 0] in OP_list:
            index = OP_list.index([0, 0])
        else:
            index = None

        return index

    def get_interp_weights(self, Id, Iq) -> dict[int, np.ndarray]:
        """Weights of the simulations of the table interpolating the operating points (Id, Iq) linearly on the grid:
        the (at most) 4 corners of the cell of each point

        A quantity of the outputs at (Id[i], Iq[i]) is the sum of the weights[index][i] * quantity of the simulation
        ``index``.

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        Id : float or ndarray
            d-axis RMS current(s) [Arms] (N,)
        Iq : float or ndarray
            q-axis RMS current(s) [Arms] (N,)

        Returns
        -------
        weights : dict
            Weights (N,) by index of the simulation in the table, for the simulations of nonzero weight
        """
        OP_matrix = self.get_OP_array("Id", "Iq")
        grid = _Grid(OP_matrix[:, 0], OP_matrix[:, 1])
        index_grid = np.zeros((grid.Id.size, grid.Iq.size), dtype=int)
        index_grid[grid.jd, grid.jq] = np.arange(OP_matrix.shape[0])
        Id, Iq = np.broadcast_arrays(np.atleast_1d(Id), np.atleast_1d(Iq))
        d0, d1, td = _cell(grid.Id, Id, "Id")
        q0, q1, tq = _cell(grid.Iq, Iq, "Iq")
        weights_OP = np.zeros((OP_matrix.shape[0], Id.size))
        points = np.arange(Id.size)
        for jd, jq, weight in (
            (d0, q0, (1 - td) * (1 - tq)),
            (d0, q1, (1 - td) * tq),
            (d1, q0, td * (1 - tq)),
            (d1, q1, td * tq),
        ):
            np.add.at(weights_OP, (index_grid[jd, jq], points), weight)
        return {
            int(index): weights_OP[index]
            for index in np.flatnonzero(np.any(weights_OP != 0, axis=1))
        }

    def get_Phi_dqh_mag(self) -> DataND | None:
        """Get magnet flux linkage over time in DQH frame

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        ----------
        Phi_dqh_mag : DataND
            magnets flux linkage in dqh frame (Nt_tot, 3)
        """

        if self.Phi_dqh_mag is None:
            # Find Id=Iq=0
            ii = self.get_index_open_circuit()

            if ii is not None:
                stator_label = self.simu.machine.stator.get_label(
                    machine=self.simu.machine
                )

                phase_dir = self.get_output(ii).elec.phase_dir

                # Integrate stator winding flux contained in LUT over z
                Phi_wind_slice = self.get_output(ii).mag.Phi_wind_slice
                if Phi_wind_slice is None:
                    raise ValueError(
                        f"The simulation {ii} of the look-up table has no winding flux"
                        " (OutMag.Phi_wind_slice)"
                    )
                Phi_wind0 = Phi_wind_slice[stator_label].get_data_along(
                    "time", "phase", "z=integrate"
                )

                # dqh transform
                Phi_dqh_mag = Phi_wind0.n2dqh(
                    is_dqh_rms=True,
                    phase_dir=phase_dir,
                )

                # Store for next call
                self.Phi_dqh_mag = Phi_dqh_mag

        return self.Phi_dqh_mag

    def get_Phi_dqh_mag_mean(self) -> np.ndarray | None:
        """Get the mean magnets flux linkage in DQH frame

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        ----------
        Phi_dqh_mag_mean : ndarray
            mean magnets flux linkage in dqh frame (3,)
        """

        if self.phidm is not None and len(self.output_list) == 0:
            # Table reduced to its grid
            return np.array([self.phidm, 0, 0])

        eec = self.get_eec()

        if eec is not None and eec.Phid_mag is not None and eec.Phiq_mag is not None:
            Phi_dqh_mag_mean = np.array([eec.Phid_mag, eec.Phiq_mag, 0])
        else:
            # Get stator winding flux due to magnets
            Phi_dqh_mag = self.get_Phi_dqh_mag()

            if Phi_dqh_mag is not None:
                # Get mean value
                Phi_dqh_mag_mean = Phi_dqh_mag.get_along("time=mean", "phase")[
                    Phi_dqh_mag.symbol
                ]
                # Store in eec for further use
                if eec is None:
                    eec = EEC_PMSM()
                    elec = self.simu.elec
                    if elec is None:
                        elec = Electrical()
                        self.simu.elec = elec
                    elec.eec = eec
                eec.Phid_mag = float(Phi_dqh_mag_mean[0])
                eec.Phiq_mag = float(Phi_dqh_mag_mean[1])

            else:
                Phi_dqh_mag_mean = None

        return Phi_dqh_mag_mean

    def get_Phi_dqh_mean(self) -> np.ndarray:
        """Get the mean value of stator flux along dqh axes

        Parameters
        ----------
        self : LUTdq
            a LUTdq object

        Returns
        ----------
        Phi_dqh_mean : ndarray
            mean flux linkage in dqh frame (N_dq, 3)
        """

        if self.Phi_dqh_mean is None:
            N_OP = len(self.output_list)

            Phi_dqh_mean = np.zeros((N_OP, 3))

            stator_label = self.simu.machine.stator.get_label(machine=self.simu.machine)

            phase_dir = self.get_output(0).elec.phase_dir

            for ii in range(N_OP):
                eec_i = self.get_output(ii).elec.eec

                if (
                    eec_i is not None
                    and eec_i.Phid is not None
                    and eec_i.Phiq is not None
                ):
                    # Get values from eec
                    Phi_dqh_mean[ii, :] = np.array([eec_i.Phid, eec_i.Phiq, 0])

                else:
                    # Integrate stator winding flux contained in LUT over z
                    Phi_wind_slice = self.get_output(ii).mag.Phi_wind_slice
                    if Phi_wind_slice is None:
                        raise ValueError(
                            f"The simulation {ii} of the look-up table has no winding flux"
                            " (OutMag.Phi_wind_slice)"
                        )
                    Phi_wind = Phi_wind_slice[stator_label].get_data_along(
                        "time", "phase", "z=integrate"
                    )

                    # dqh transform
                    Phi_dqh = Phi_wind.n2dqh(
                        is_dqh_rms=True,
                        phase_dir=phase_dir,
                    )
                    # mean over time axis
                    Phi_dqh_mean[ii, :] = Phi_dqh.get_along("time=mean", "phase")[
                        Phi_dqh.symbol
                    ]

                    # Store values in eec for further use
                    if eec_i is None:
                        eec_i = EEC_PMSM()
                        self.get_output(ii).elec.eec = eec_i
                    eec_i.Phid = float(Phi_dqh_mean[ii, 0])
                    eec_i.Phiq = float(Phi_dqh_mean[ii, 1])

            # Store for next call
            self.Phi_dqh_mean = Phi_dqh_mean

        return self.Phi_dqh_mean

    def interp(self, name: str, Id, Iq):
        """Value of a quantity of the grid at (Id, Iq), interpolated linearly (NaN out of the grid)

        The grid is computed from the simulations of the table when it is not set (``comp_grid``).

        Parameters
        ----------
        self : LUTdq
            a LUTdq object
        name : str
            Quantity of the grid (``GRID_QUANTITIES``: "phid", "Lds", "Tem_av"...)
        Id : float or ndarray
            d-axis RMS current(s) [Arms]
        Iq : float or ndarray
            q-axis RMS current(s) [Arms]

        Returns
        -------
        value : float or ndarray
            Interpolated value(s), of the shape of Id and Iq
        """
        if name not in self.GRID_QUANTITIES:
            raise ValueError(
                f"{name} is not a quantity of the grid: {', '.join(self.GRID_QUANTITIES)}"
            )
        if self.Id is None or self.Iq is None:
            self.comp_grid()
        Id_grid, Iq_grid, values = self.Id, self.Iq, getattr(self, name)
        assert Id_grid is not None and Iq_grid is not None  # Set by comp_grid
        if values is None:
            raise ValueError(
                f"The grid has no {name} values: the simulations of the table did not compute it"
            )
        interpolant = scipy_interpolate.RegularGridInterpolator(
            (Id_grid, Iq_grid), values, method="linear", bounds_error=False
        )
        value = interpolant((Id, Iq))
        return float(value) if np.ndim(value) == 0 else value


class _Grid:
    """Rectangular grid of the operating points of a table"""

    def __init__(self, Id_OP: np.ndarray, Iq_OP: np.ndarray):
        self.Id, self.jd = np.unique(Id_OP, return_inverse=True)
        """Currents of the grid, increasing, and the position of each operating point on them"""
        self.Iq, self.jq = np.unique(Iq_OP, return_inverse=True)
        """Currents of the grid, increasing, and the position of each operating point on them"""
        N = Id_OP.size
        points = np.unique(np.column_stack([self.jd, self.jq]), axis=0)
        if self.Id.size * self.Iq.size != N or points.shape[0] != N:
            raise ValueError(
                f"The {N} operating points are not a grid of their {self.Id.size} Id and {self.Iq.size} Iq values"
                " (each (Id, Iq) once)"
            )

    def values(self, values_OP: np.ndarray) -> np.ndarray:
        """Values on the grid (Nd, Nq, ...) from the values of the operating points (N_OP, ...)"""
        values_OP = np.asarray(values_OP)
        values = np.zeros((self.Id.size, self.Iq.size) + values_OP.shape[1:])
        values[self.jd, self.jq] = values_OP
        return values


def _secant(flux: np.ndarray, current: np.ndarray, axis: int) -> np.ndarray:
    """flux / current along an axis; at a zero current, the mean of the values at the neighbouring currents
    (NaN for a single current of 0)"""
    shape = [1, 1]
    shape[axis] = -1
    is_zero = current == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        L = flux / np.where(is_zero, np.nan, current).reshape(shape)
    for index in np.flatnonzero(is_zero).tolist():
        neighbours = [ii for ii in (index - 1, index + 1) if 0 <= ii < current.size]
        if neighbours:
            L[_along(axis, index)] = np.mean(
                [L[_along(axis, ii)] for ii in neighbours], axis=0
            )
    return L


def _cell(values: np.ndarray, x: np.ndarray, name: str):
    """Cell of increasing grid values holding each x: indices of its bounds and position in it (0 to 1); a single
    value is a cell of its own"""
    tol = 1e-9 * max(1.0, float(np.max(np.abs(values))))
    if np.any(x < values[0] - tol) or np.any(x > values[-1] + tol):
        raise ValueError(
            f"{name} = {x.min():g} to {x.max():g} A out of the grid of the look-up table ({values[0]:g} to"
            f" {values[-1]:g} A)"
        )
    if values.size == 1:
        zero = np.zeros(x.size, dtype=int)
        return zero, zero, np.zeros(x.size)
    i0 = np.clip(np.searchsorted(values, x, side="right") - 1, 0, values.size - 2)
    position = (x - values[i0]) / (values[i0 + 1] - values[i0])
    return i0, i0 + 1, np.clip(position, 0, 1)


def _gradient(
    flux: np.ndarray, current: np.ndarray, axis: int, secant: np.ndarray
) -> np.ndarray:
    """d(flux) / d(current) along an axis, by finite differences (a single current: the secant inductance)"""
    if current.size == 1:
        return secant.copy()
    return np.asarray(np.gradient(flux, current, axis=axis))


def _along(axis: int, index: int) -> tuple:
    """Index of the row (axis 0) or column (axis 1) of a matrix"""
    return (index, slice(None)) if axis == 0 else (slice(None), index)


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
