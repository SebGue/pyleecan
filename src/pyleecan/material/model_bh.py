from __future__ import annotations

from typing import TYPE_CHECKING, Any
import numpy as np
from pydantic import Field

from pyleecan._core.lazy_modules import scipy_optimize
from pyleecan._core.pyleecan_model import PyleecanModel


class ModelBH(PyleecanModel):
    """Abstract class for BH curve model

    Attributes
    ----------
    Bmax : float or None
        Max value of B for extrapolation
        Unit: T; Default: 2.31
    Hmax : float or None
        Max value of H for extrapolation
        Unit: A/m; Default: None
    delta : float or None
        Step value for H
        Unit: A/m; Default: 100
    """

    Bmax: float | None = Field(default=2.31, json_schema_extra={"unit": "T"})
    """Max value of B for extrapolation"""
    Hmax: float | None = Field(default=None, json_schema_extra={"unit": "A/m"})
    """Max value of H for extrapolation"""
    delta: float | None = Field(default=100, json_schema_extra={"unit": "A/m"})
    """Step value for H"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def BH_func(self, *args: Any, **kwargs: Any) -> Any: ...

    # Inlined from Methods.Material.ModelBH.fit_model
    def fit_model(self, BH: np.ndarray) -> np.ndarray:
        """
        Fit the BH model parameters based on input B(H) curve of the material, and perform extrapolation.

        Parameters
        ----------
        self : ModelBH
            a ModelBH object
        BH: numpy.ndarray
            B(H) input values
        Bmax: float
            Maximum B value required
        Hmax: float
            Maximum H value required

        Returns
        -------
        new_BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """
        Bmax = self.Bmax
        Hmax = self.Hmax

        H = BH[:, 0]
        B = BH[:, 1]

        # Find the optimum parameter for curve fitting
        popt, _ = scipy_optimize.curve_fit(
            self.BH_func, H, B, p0=np.array([self.param1, self.param2])
        )

        param1 = popt[0]
        param2 = popt[1]

        self.param1 = param1
        self.param2 = param2

        # Idea to use scipy to find Hmax corresponding to Bmax
        # def Langevin_root(H):
        #     B = Bs * (np.cosh(H / a) / np.sinh(H / a) - a / H)
        #     return B - self.Bmax_extrapolate

        # x1 = BH[-1, 0]*(2 - BH[-2, 0]/BH[-1, 0])
        # x0 = BH[-1, 0]
        # Hmax = root_scalar(Langevin_root, x0=x0, x1=x1)

        # Hmax is defined from Bmax if it exists
        if Bmax is not None:
            delta = H[-1] * 0.01
            Hmax = H[-1]
            iteration = 0
            new_B = B[-1]
            while new_B < Bmax and iteration < 1000:
                Hmax += delta
                iteration += 1
                new_B = self.BH_func(Hmax, param1, param2)

        # Either imposed from method call or calculated from Bmax
        if Hmax is not None:
            if Bmax is None:
                # Same step as the extrapolation up to Bmax (1% of the last H)
                iteration = max(int(np.ceil((Hmax - H[-1]) / (H[-1] * 0.01))), 0)
            added_H = np.linspace(H[-1], Hmax, iteration)
            new_H = np.hstack((H, added_H))
            new_B = self.BH_func(new_H, param1, param2)

            new_BH = np.zeros((len(new_H), 2))
            new_BH[:, 0] = new_H
            new_BH[:, 1] = new_B

        # Last special case: the BH curve is recalculated from the initial H values (then it is not an extrapolation, but a smoothing of the data based on the analytical model)
        else:
            new_B = self.BH_func(H, param1, param2)
            new_BH = np.column_stack((H, new_B))

        return new_BH

    # Inlined from Methods.Material.ModelBH.get_BH
    def get_BH(self) -> np.ndarray | None:
        """
        Return the B(H) curve of the material (by default do nothing).

        Parameters
        ----------
        self : ModelBH
            a ModelBH object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        return None
