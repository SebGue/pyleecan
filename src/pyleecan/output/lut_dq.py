from __future__ import annotations

from collections.abc import Callable
from logging import Logger
from typing import ClassVar, Literal, cast

import numpy as np

from pyleecan._core.lazy_modules import scipy_interpolate, scipy_optimize
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.electrical import Electrical
from pyleecan.output.lut import LUT
from pyleecan.scidatatool.data_nd import DataND
from pyleecan.scidatatool.data_time import DataTime


class LUTdq(LUT):
    """Look-up table on a grid of dq currents: the simulations of its operating points and their grid.

    The grid is reduced from the simulations (flux linkages, inductances, torque); the values are interpolated
    on it.

    The operating points are a rectangular grid of (Id, Iq) (``UseCaseLUTdq``). The grid is computed from the
    simulations when it is first needed (``comp_grid``); a table may hold the grid only, without the outputs of its
    simulations.

    Attributes
    ----------
    Phi_dqh_mean : ndarray or None, default None
        RMS stator winding flux table in dqh frame (including magnets and currents given by I_dqh) [Wbrms]
    Phi_dqh_mag : DataND or None, default None
        RMS stator winding flux linkage spectrum in dqh frame including harmonics (only magnets) [Wbrms]
    Id : ndarray or None, default None
        D-axis RMS currents of the grid, increasing (Nd,) [Arms]
    Iq : ndarray or None, default None
        Q-axis RMS currents of the grid, increasing (Nq,) [Arms]
    phid : ndarray or None, default None
        D-axis flux linkage, magnets included (Nd, Nq) [Wbrms]
    phiq : ndarray or None, default None
        Q-axis flux linkage (Nd, Nq) [Wbrms]
    phidm : float or None, default None
        D-axis flux linkage of the magnets (open circuit) [Wbrms]
    Lds : ndarray or None, default None
        D-axis secant inductance, (phid - phidm) / Id (Nd, Nq) [H]
    Lqs : ndarray or None, default None
        Q-axis secant inductance, phiq / Iq (Nd, Nq) [H]
    Ldi : ndarray or None, default None
        D-axis incremental inductance, d(phid) / d(Id) (Nd, Nq) [H]
    Lqi : ndarray or None, default None
        Q-axis incremental inductance, d(phiq) / d(Iq) (Nd, Nq) [H]
    Tem_av : ndarray or None, default None
        Average electromagnetic torque (Nd, Nq) [N.m]
    Tem_rip_pp : ndarray or None, default None
        Peak to peak torque ripple (Nd, Nq) [N.m]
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

    Phi_dqh_mean: NDArray | None = None
    Phi_dqh_mag: DataND | None = None
    Id: NDArray | None = None
    Iq: NDArray | None = None
    phid: NDArray | None = None
    phiq: NDArray | None = None
    phidm: float | None = None
    Lds: NDArray | None = None
    Lqs: NDArray | None = None
    Ldi: NDArray | None = None
    Lqi: NDArray | None = None
    Tem_av: NDArray | None = None
    Tem_rip_pp: NDArray | None = None

    def comp_grid(self) -> None:
        """Compute the grid from the simulations of the table: flux linkages, secant and incremental inductances,
        torque.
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
        interp_method: Literal["linear", "spline"] = "linear",
        objective: Literal["torque", "efficiency"] = "torque",
    ) -> dict:
        """Operating point of Maximum Torque Per Ampere at a speed, within the voltage and current limits.

        An optimization (``scipy.optimize.minimize``, SLSQP) started from the best point of a grid of currents: the
        largest torque within the current and voltage limits, then, below full load, the best point giving the
        torque of the load rate (a fraction of this largest torque) within the limits. The flux linkages (and the
        losses of the simulations) are interpolated on the grid of the table.

        Parameters
        ----------
        N0 : float
            Speed [rpm]
        Rs : float
            Stator phase resistance [Ohm] (not in the table: computed by the electrical model)
        Urms_max : float
            Maximum RMS phase voltage [Vrms]
        Irms_max : float
            Maximum RMS phase current [Arms]
        load_rate : float
            Torque asked, as a fraction of the maximum torque at N0 (1: the maximum torque; 0: no torque)
        n_interp : int
            Number of points of the starting grid, shared between d and q in proportion to the currents of the table
        interp_method : {"linear", "spline"}
            Interpolation of the flux linkages of the table: "linear" (as ``interp``), or a spline (cubic, or of
            the degree the number of currents allows: smooth, but it may overshoot between the points of the table)
        objective : {"torque", "efficiency"}
            Point below full load: "torque", the lowest current giving the torque asked (MTPA); "efficiency", the
            lowest losses (Joule losses and the losses of the simulations of the table, if any: maximum efficiency)

        Returns
        -------
        out_dict : dict
            Currents, voltages, flux linkages, torque, powers and efficiency of the operating point
        """
        if interp_method not in ("linear", "spline"):
            raise ValueError(
                f"interp_method: 'linear' or 'spline', not {interp_method!r}"
            )
        if objective not in ("torque", "efficiency"):
            raise ValueError(f"objective: 'torque' or 'efficiency', not {objective!r}")
        if not 0 <= load_rate <= 1:
            raise ValueError(f"load_rate between 0 and 1, not {load_rate}")
        machine = self.simu.machine
        qs = machine.stator.winding.qs
        p = machine.get_pole_pair_number()
        ws = 2 * np.pi * N0 / 60 * p  # Electrical pulsation
        Id_min, Id_max, Iq_min, Iq_max, Nd, Nq = _search_grid(self, n_interp)
        flux = _flux_interpolant(self, interp_method)
        # The base Simulation (a table reduced to its grid) has no loss model
        if getattr(self.simu, "loss", None) is not None:
            losses = _loss_interpolant(self, N0=N0)
            losses_wo_joule = _loss_interpolant(
                self, N0=N0, exclude_models=["LossModelWinding"]
            )
        else:
            losses = losses_wo_joule = None

        def values(Id: np.ndarray, Iq: np.ndarray) -> dict[str, np.ndarray]:
            """Flux linkages, voltages, torque, losses and powers at the currents."""
            Id, Iq = np.atleast_1d(Id), np.atleast_1d(Iq)
            Phid, Phiq = flux(Id, Iq)
            Ud = Rs * Id - Phiq * ws
            Uq = Rs * Iq + Phid * ws
            if losses is not None and losses_wo_joule is not None:
                Ploss = np.sum(losses(Id, Iq), axis=1)
                # The input power covers the electrical power and the losses other than Joule
                P_in = qs * (Ud * Id + Uq * Iq) + np.sum(
                    losses_wo_joule(Id, Iq), axis=1
                )
            else:  # Stator Joule losses only
                Ploss = qs * Rs * (Id**2 + Iq**2)
                P_in = qs * (Ud * Id + Uq * Iq)
            return {
                "Id": Id,
                "Iq": Iq,
                "Phid": Phid,
                "Phiq": Phiq,
                "Ud": Ud,
                "Uq": Uq,
                "U": np.hypot(Ud, Uq),
                "I": np.hypot(Id, Iq),
                "Tem": qs * p * (Phid * Iq - Phiq * Id),
                "Ploss": Ploss,
                "P_in": P_in,
                "P_out": P_in - Ploss,
            }

        cache: dict[tuple[float, float], dict[str, np.ndarray]] = {}

        def value(name: str):
            """Function of the currents [Id, Iq] giving one value, for the optimizer.

            The values of the last point are kept: the objective and the constraints are computed at the same points.
            """

            def function(x) -> float:
                key = (float(x[0]), float(x[1]))
                if key not in cache:
                    cache.clear()
                    cache[key] = values(np.array([key[0]]), np.array([key[1]]))
                return float(cache[key][name][0])

            return function

        Id_grid, Iq_grid = np.meshgrid(
            np.linspace(Id_min, Id_max, Nd), np.linspace(Iq_min, Iq_max, Nq)
        )
        grid = values(Id_grid.ravel(), Iq_grid.ravel())
        limits = [
            {"type": "ineq", "fun": lambda x: 1 - _MARGIN - value("U")(x) / Urms_max},
            {"type": "ineq", "fun": lambda x: 1 - _MARGIN - value("I")(x) / Irms_max},
        ]
        in_limits = (grid["U"] <= Urms_max) & (grid["I"] <= Irms_max)

        # Largest torque within the limits
        x = _optimize(
            lambda x: -value("Tem")(x),
            grid,
            score=-grid["Tem"],
            feasible=in_limits,
            constraints=limits,
            bounds=[(Id_min, Id_max), (Iq_min, Iq_max)],
            logger=get_logger(self),
        )
        if load_rate < 1:
            Tem_asked = load_rate * value("Tem")(x)
            cost = "I" if objective == "torque" else "Ploss"
            if load_rate == 0 or Tem_asked <= 0:  # No torque
                torque = {"type": "eq", "fun": lambda x: value("Tem")(x) / qs / p}
                at_torque = np.abs(grid["Tem"]) <= np.min(
                    np.abs(grid["Tem"][in_limits]), initial=np.inf
                )
            else:
                torque = {
                    "type": "ineq",
                    "fun": lambda x: value("Tem")(x) / Tem_asked - 1,
                }
                at_torque = grid["Tem"] >= Tem_asked
            x = _optimize(
                value(cost),
                grid,
                score=grid[cost],
                feasible=in_limits & at_torque,
                constraints=[*limits, torque],
                bounds=[(Id_min, Id_max), (Iq_min, Iq_max)],
                logger=get_logger(self),
                start=x,
            )
        point = {name: float(array[0]) for name, array in values(x[0], x[1]).items()}

        # Launch warnings
        if point["U"] > Urms_max * (1 + _TOLERANCE):
            get_logger(self).warning("Voltage constraint cannot be reached")
        if point["I"] > Irms_max * (1 + _TOLERANCE):
            get_logger(self).warning("Current constraint cannot be reached")

        out_dict = {}
        # Calculate efficiency
        out_dict["P_in"] = point["P_in"]
        out_dict["P_out"] = point["P_out"]
        eff = out_dict["P_out"] / out_dict["P_in"] if out_dict["P_in"] != 0 else 0
        out_dict["efficiency"] = eff if eff > 0 else 0
        out_dict["Tem_av"] = point["Tem"]
        # Store voltage and currents
        for name in ("Id", "Iq", "Ud", "Uq", "Phid", "Phiq"):
            out_dict[name] = point[name]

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
        if point["Id"] != 0:
            out_dict["Ld"] = (point["Phid"] - out_dict["Phid_mag"]) / point["Id"]
        if point["Iq"] != 0:
            out_dict["Lq"] = point["Phiq"] / point["Iq"]

        # Calculate torque ripple
        if self.Tem_rip_pp is not None:
            Tem_rip_pp = self.interp("Tem_rip_pp", point["Id"], point["Iq"])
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
        linkages (and the losses of the simulations) interpolated on the grid of the table.

        Parameters
        ----------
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
        """The table reduced to its grid, without the outputs of its simulations (computed first if needed).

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
        grid.

        Parameters
        ----------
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
        """Get index of open circuit point in output list.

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
        the (at most) 4 corners of the cell of each point.

        A quantity of the outputs at (Id[i], Iq[i]) is the sum of the weights[index][i] * quantity of the simulation
        ``index``.

        Parameters
        ----------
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
        """Get magnet flux linkage over time in DQH frame.

        Returns
        -------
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
                if not Phi_wind_slice:
                    raise ValueError(
                        f"The simulation {ii} of the look-up table has no winding flux"
                        " (OutMag.Phi_wind_slice)"
                    )
                Phi_wind0 = cast(
                    DataTime,  # Along time
                    Phi_wind_slice[stator_label].get_data_along(
                        "time", "phase", "z=integrate"
                    ),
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
        """Get the mean magnets flux linkage in DQH frame.

        Returns
        -------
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
        """Get the mean value of stator flux along dqh axes.

        Returns
        -------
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
                    if not Phi_wind_slice:
                        raise ValueError(
                            f"The simulation {ii} of the look-up table has no winding flux"
                            " (OutMag.Phi_wind_slice)"
                        )
                    Phi_wind = cast(
                        DataTime,  # Along time
                        Phi_wind_slice[stator_label].get_data_along(
                            "time", "phase", "z=integrate"
                        ),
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
        """Value of a quantity of the grid at (Id, Iq), interpolated linearly (NaN out of the grid).

        The grid is computed from the simulations of the table when it is not set (``comp_grid``).

        Parameters
        ----------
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

    def _get_OP_values(self, name: str) -> np.ndarray | None:
        """Values of a quantity of the magnetic outputs for each operating point: its data keeper, or the outputs
        of the simulations (None when they do not have it).
        """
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


class _Grid:
    """Rectangular grid of the operating points of a table."""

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
        """Values on the grid (Nd, Nq, ...) from the values of the operating points (N_OP, ...)."""
        values_OP = np.asarray(values_OP)
        values = np.zeros((self.Id.size, self.Iq.size) + values_OP.shape[1:])
        values[self.jd, self.jq] = values_OP
        return values


def _secant(flux: np.ndarray, current: np.ndarray, axis: int) -> np.ndarray:
    """Flux / current along an axis; at a zero current, the mean of the values at the neighbouring currents
    (NaN for a single current of 0).
    """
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
    value is a cell of its own.
    """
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
    """d(flux) / d(current) along an axis, by finite differences (a single current: the secant inductance)."""
    if current.size == 1:
        return secant.copy()
    return np.asarray(np.gradient(flux, current, axis=axis))


def _along(axis: int, index: int) -> tuple:
    """Index of the row (axis 0) or column (axis 1) of a matrix."""
    return (index, slice(None)) if axis == 0 else (slice(None), index)


def _interp_flux(
    LUT: LUTdq, Id: np.ndarray, Iq: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Flux linkages of the grid of the table at (Id, Iq); an error out of the grid."""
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
    exclude_models: list[str] | None = None,
) -> np.ndarray:
    """Losses of the simulations of the table at the speed N0, interpolated on its grid at (Id, Iq) (N, 5):
    joule, stator core, magnets, rotor core, proximity (meant for LossFEA, its model names).
    """
    return _loss_interpolant(LUT, N0=N0, exclude_models=exclude_models)(Id, Iq)


def _search_grid(
    LUT: LUTdq, n_interp: int
) -> tuple[float, float, float, float, int, int]:
    """Bounds of the currents of the table and numbers of currents of the search grid along d and q (n_interp shared
    in proportion to the currents of the table, the grid computed if needed).
    """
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


_TOLERANCE = 1e-6
"""Relative tolerance of the constraints of the MTPA (voltage, current, torque)"""
_MARGIN = 1e-9
"""Relative margin of the optimizer inside the voltage and current limits: a point on a limit stays below it"""


def _flux_interpolant(
    LUT: LUTdq, method: str
) -> Callable[[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]:
    """Flux linkages of the grid of the table as a function of (Id, Iq), built once.

    Linear or spline interpolation; an error out of the grid.
    """
    if LUT.Id is None or LUT.Iq is None:
        LUT.comp_grid()
    Id, Iq, phid, phiq = LUT.Id, LUT.Iq, LUT.phid, LUT.phiq
    assert Id is not None and Iq is not None  # Set by comp_grid
    if phid is None or phiq is None:
        raise ValueError(
            "The grid has no flux linkages: the simulations of the table did not compute them"
        )
    if method == "linear":
        interp_d = scipy_interpolate.RegularGridInterpolator(
            (Id, Iq), phid, method="linear", bounds_error=False
        )
        interp_q = scipy_interpolate.RegularGridInterpolator(
            (Id, Iq), phiq, method="linear", bounds_error=False
        )

        def interp(name_values, i_d, i_q):
            return np.atleast_1d(name_values((i_d, i_q)))

        functions = (interp_d, interp_q)
    else:
        if Id.size < 2 or Iq.size < 2:
            raise ValueError(
                "The spline interpolation needs at least two currents along d and q in the table: use 'linear'"
            )
        kx, ky = min(3, Id.size - 1), min(3, Iq.size - 1)
        spline_d = scipy_interpolate.RectBivariateSpline(Id, Iq, phid, kx=kx, ky=ky)
        spline_q = scipy_interpolate.RectBivariateSpline(Id, Iq, phiq, kx=kx, ky=ky)

        def interp(spline, i_d, i_q):
            inside = (i_d >= Id[0]) & (i_d <= Id[-1]) & (i_q >= Iq[0]) & (i_q <= Iq[-1])
            return np.where(inside, spline.ev(i_d, i_q), np.nan)

        functions = (spline_d, spline_q)

    def flux(i_d: np.ndarray, i_q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        Phid, Phiq = (interp(function, i_d, i_q) for function in functions)
        if np.any(np.isnan(Phid)) or np.any(np.isnan(Phiq)):
            raise ValueError(
                "Currents out of the grid of the look-up table: Id in"
                f" [{np.min(Id)}, {np.max(Id)}], Iq in [{np.min(Iq)}, {np.max(Iq)}]"
            )
        return Phid, Phiq

    return flux


def _loss_interpolant(
    LUT: LUTdq, *, N0: float, exclude_models: list[str] | None = None
) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """Losses of the simulations of the table at the speed N0 as a function of (Id, Iq), built once.

    Interpolated linearly on the grid (N, 5): joule, stator core, magnets, rotor core, proximity (meant for LossFEA,
    its model names).
    """
    if exclude_models is None:
        exclude_models = []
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
    return lambda Id, Iq: np.atleast_2d(interpolant((Id, Iq)))


def _optimize(
    fun: Callable[[np.ndarray], float],
    grid: dict[str, np.ndarray],
    *,
    score: np.ndarray,
    feasible: np.ndarray,
    constraints: list[dict],
    bounds: list[tuple[float, float]],
    logger: Logger,
    start: np.ndarray | None = None,
) -> np.ndarray:
    """Currents [Id, Iq] minimizing fun within the constraints, by SLSQP.

    Started from the feasible point of the grid of lowest score (else from start, or the point of the grid nearest
    the constraints); the starting point kept when the result of SLSQP does not meet the constraints or is not
    better.
    """

    def violation(x: np.ndarray) -> float:
        """Sum of the violations of the constraints (relative)."""
        return sum(
            abs(c["fun"](x)) if c["type"] == "eq" else max(0.0, -c["fun"](x))
            for c in constraints
        )

    points = np.column_stack([grid["Id"], grid["Iq"]])
    if np.any(feasible):
        x0 = points[np.flatnonzero(feasible)[np.argmin(score[feasible])]]
    elif start is not None:
        x0 = np.asarray(start, dtype=float)
    else:
        x0 = points[np.argmin([violation(point) for point in points])]
    result = scipy_optimize.minimize(
        fun,
        x0,
        method="SLSQP",
        bounds=bounds,
        constraints=constraints,
        options={"ftol": 1e-10, "maxiter": 200},
    )
    x = np.clip(result.x, [b[0] for b in bounds], [b[1] for b in bounds])
    if violation(x) <= _TOLERANCE and (violation(x0) > _TOLERANCE or fun(x) <= fun(x0)):
        return x
    if violation(x0) <= violation(x):
        logger.debug(
            f"MTPA: SLSQP did not improve the starting point ({result.message})"
        )
        return x0
    return x
