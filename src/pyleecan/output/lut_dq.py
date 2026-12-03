from __future__ import annotations

from typing import Any, ClassVar

import numpy as np
from pydantic import Field

from pyleecan._core.lazy_modules import scipy_interpolate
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
