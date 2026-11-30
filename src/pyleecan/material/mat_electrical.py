from __future__ import annotations

import numpy as np
from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.pyleecan_model import PyleecanModel


class MatElectrical(PyleecanModel):
    """material electrical properties

    Attributes
    ----------
    rho : float or None
        Resistivity at 20 deg C
        Unit: ohm.m; Default: 0; Minimum: 0
    epsr : float or None
        Relative dielectric constant
        Default: 1; Minimum: 0
    alpha : float or None
        Thermal resistivity coefficient
        Unit: 1/K; Default: 0; Minimum: 0
    """

    rho: float | None = Field(default=0, ge=0, json_schema_extra={"unit": "ohm.m"})
    """Resistivity at 20 deg C"""
    epsr: float | None = Field(default=1, ge=0)
    """Relative dielectric constant"""
    alpha: float | None = Field(default=0, ge=0, json_schema_extra={"unit": "1/K"})
    """Thermal resistivity coefficient"""

    # Inlined from Methods.Material.MatElectrical.get_conductivity
    def get_conductivity(self, T_op: float | None = None, T_ref: float = 20) -> float:
        """Get conductivity for given temperature T_op

        Parameters
        ----------
        self : MatElectrical
            a MatElectrical object
        T_op: float
            Material operational temperature [degC]
        T_ref: float
            Material reference temperature [degC]

        Returns
        -------
        sigma: float
            Electric conductivity [S]
        """

        if T_op is None:
            T_op = T_ref

        if self.rho is None:
            raise Exception("Cannot calculate conductivity if rh0 is None")

        if self.rho == 0:
            sigma = np.inf

        else:
            rho = self.get_resistivity(T_op, T_ref)
            sigma = 1 / rho

        return sigma

    # Inlined from Methods.Material.MatElectrical.get_resistivity
    def get_resistivity(self, T_op: float | None = None, T_ref: float = 20) -> float:
        """Get resistivity for given temperature T_op

        Parameters
        ----------
        self : MatElectrical
            a MatElectrical object
        T_op: float
            Material operational temperature [degC]
        T_ref: float
            Material reference temperature [degC]

        Returns
        -------
        rho: float
            Electric resistivity [ohm.m]
        """

        if T_op is None:
            T_op = T_ref

        if self.rho is None:
            raise Exception("Cannot calculate resistivity if rho is None")

        # Update resistivity
        rho = self.rho * (1 + needed(self.alpha, "alpha") * (T_op - T_ref))

        return rho
