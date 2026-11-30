# v2
# Experimental pydantic model generated from Generator/ClassesRef/Material/ModelBH_Langevin.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from math import isnan
from typing import ClassVar

import numpy as np
from pydantic import Field

from pyleecan.Classes_pydantic.material.model_bh import ModelBH


class ModelBH_Langevin(ModelBH):
    """Abstract class for BH curve model

    Attributes
    ----------
    Bs : float or None
        To enforc Saturation flux density
        Unit: T; Default: None
    a : float or None
        To enforce Saturation parameter a
        Default: None
    param1 : float
        Init value for Bs for fitting algorithm
        Default: 1.89
    param2 : float
        Init value for a for fitting algorithm
        Default: 240
    """

    Bs: float | None = Field(default=None, json_schema_extra={"unit": "T"})
    """To enforc Saturation flux density"""
    a: float | None = None
    """To enforce Saturation parameter a"""
    param1: float = 1.89
    """Init value for Bs for fitting algorithm"""
    param2: float = 240
    """Init value for a for fitting algorithm"""

    _package: ClassVar[str] = "Material"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Material.ModelBH_Langevin.BH_func
    def BH_func(self, H: float | np.ndarray, Bs: float, a: float) -> float | np.ndarray:
        """
        Return the B from H according to Langevin model.

        Parameters
        ----------
        self : ModelBH_Langevin
            a ModelBH_Langevin object

        Returns
        -------
        B: numpy.ndarray
            B(H) values

        """
        B = Bs * (np.cosh(H / a) / np.sinh(H / a) - a / H)

        if isinstance(B, np.ndarray):
            B[np.argwhere(np.isnan(B))] = Bs
            B[np.argwhere(H == 0)] = 0
        elif isnan(B):
            if H == 0:
                B = 0
            else:
                B = Bs

        return B

    # Inlined from Methods.Material.ModelBH_Langevin.get_BH
    def get_BH(self) -> np.ndarray | None:
        """
        Return the B(H) curve of the material according to Langevin model.

        Parameters
        ----------
        self : ModelBH
            a ModelBH object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """
        H0 = 1
        Bmax = self.Bmax
        if self.Bs is not None and self.a is not None:
            if Bmax is not None:
                delta = self.delta
                Hmax = H0
                iteration = 0
                new_B = 0
                while new_B < Bmax and iteration < 1000:
                    Hmax += delta
                    iteration += 1
                    new_B = self.BH_func(Hmax, self.Bs, self.a)

            else:
                Hmax = self.Hmax

            if Hmax is not None:
                H = np.linspace(H0, Hmax, 200)
                B = self.BH_func(H, self.Bs, self.a)

                BH = np.zeros((len(H), 2))
                BH[:, 0] = H
                BH[:, 1] = B

                return BH
