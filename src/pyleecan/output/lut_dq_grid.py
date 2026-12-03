from __future__ import annotations

from typing import ClassVar

import numpy as np
from pydantic import Field

from pyleecan._core.lazy_modules import scipy_interpolate
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.output.lut_dq import LUTdq


class LUTdqGrid(LUTdq):
    """Look-up table on a rectangular grid of dq currents, reduced from a LUTdq: flux linkages, inductances and
    torque, without the outputs of the simulations

    Attributes
    ----------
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

    def interp(self, name: str, Id, Iq):
        """Value of a quantity of the grid at (Id, Iq), interpolated linearly (NaN out of the grid)

        Parameters
        ----------
        self : LUTdqGrid
            a LUTdqGrid object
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
        values = getattr(self, name)
        if self.Id is None or self.Iq is None or values is None:
            raise ValueError(
                f"The grid has no {name} values: set it first (set_from_LUTdq)"
            )
        interpolant = scipy_interpolate.RegularGridInterpolator(
            (self.Id, self.Iq),
            values,
            method="linear",
            bounds_error=False,
        )
        value = interpolant((Id, Iq))
        return float(value) if np.ndim(value) == 0 else value

    def set_from_LUTdq(self, LUT_dq: LUTdq) -> None:
        """Set the grid from a LUTdq computed on a rectangular grid of dq currents (VarLoadCurrent)

        Parameters
        ----------
        self : LUTdqGrid
            a LUTdqGrid object
        LUT_dq : LUTdq
            Look-up table with one simulation per (Id, Iq) of the grid, and the data keepers "Tem_av" and
            "Tem_rip_pp"
        """
        # Simulation which computed the table
        self.simu = LUT_dq.simu.model_copy(deep=True)

        Phi_dqh_mean = LUT_dq.get_Phi_dqh_mean()
        Tem_av = LUT_dq.xoutput_dict["Tem_av"].result
        Tem_rip_pp = LUT_dq.xoutput_dict["Tem_rip_pp"].result

        # Currents of the grid, increasing, and the position of each operating point on it
        OP_matrix = LUT_dq.get_OP_array("N0", "Id", "Iq")
        Id, jd = np.unique(OP_matrix[:, 1], return_inverse=True)
        Iq, jq = np.unique(OP_matrix[:, 2], return_inverse=True)
        if Id.size * Iq.size != OP_matrix.shape[0]:
            raise ValueError(
                f"The {OP_matrix.shape[0]} operating points are not a grid of the {Id.size} Id"
                f" and {Iq.size} Iq values"
            )
        shape = (Id.size, Iq.size)
        phid, phiq = np.zeros(shape), np.zeros(shape)
        self.Tem_av, self.Tem_rip_pp = np.zeros(shape), np.zeros(shape)
        phid[jd, jq] = Phi_dqh_mean[:, 0]
        phiq[jd, jq] = Phi_dqh_mean[:, 1]
        self.Tem_av[jd, jq] = Tem_av
        self.Tem_rip_pp[jd, jq] = Tem_rip_pp
        self.Id, self.Iq, self.phid, self.phiq = Id, Iq, phid, phiq

        Phi_dqh_mag_mean = LUT_dq.get_Phi_dqh_mag_mean()
        if Phi_dqh_mag_mean is None:
            raise ValueError(
                "The look-up table has no open-circuit simulation (Id=Iq=0): the flux of the"
                " magnets is not known"
            )
        phidm = float(Phi_dqh_mag_mean[0])
        self.phidm = phidm

        # Secant inductances (at a zero current: the value of the neighbouring currents)
        self.Lds = _secant(phid - phidm, Id, axis=0)
        self.Lqs = _secant(phiq, Iq, axis=1)
        # Incremental inductances, by finite differences
        self.Ldi = np.asarray(np.gradient(phid - phidm, Id, axis=0))
        self.Lqi = np.asarray(np.gradient(phiq, Iq, axis=1))


def _secant(flux: np.ndarray, current: np.ndarray, axis: int) -> np.ndarray:
    """flux / current along an axis; at a zero current, the mean of the values at the neighbouring currents"""
    shape = [1, 1]
    shape[axis] = -1
    is_zero = current == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        L = flux / np.where(is_zero, np.nan, current).reshape(shape)
    for index in np.flatnonzero(is_zero).tolist():
        neighbours = [ii for ii in (index - 1, index + 1) if 0 <= ii < current.size]
        if not neighbours:
            raise ValueError(
                "A grid with a single current of 0 has no secant inductance"
            )
        L[_along(axis, index)] = np.mean(
            [L[_along(axis, ii)] for ii in neighbours], axis=0
        )
    return L


def _along(axis: int, index: int) -> tuple:
    """Index of the row (axis 0) or column (axis 1) of a matrix"""
    return (index, slice(None)) if axis == 0 else (slice(None), index)
