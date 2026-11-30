# v2
# Experimental pydantic model generated from Generator/ClassesRef/Material/MatMagnetics.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import numpy as np
from pydantic import Field

from pyleecan.classes_common.errors import BHShapeError
from pyleecan.Classes_pydantic._legacy_model import LegacyModel
from pyleecan.Classes_pydantic.import_data.import_matrix import ImportMatrix
from pyleecan.Classes_pydantic.material.model_bh import ModelBH as _field_type_ModelBH
from pyleecan.Functions_pydantic.utils.init_fig import init_fig

if TYPE_CHECKING:
    from matplotlib.figure import Figure


class MatMagnetics(LegacyModel):
    """magnetic material properties

    Attributes
    ----------
    mur_lin : float
        Relative magnetic permeability
        Default: 1; Minimum: 0
    Brm20 : float
        magnet remanence induction at 20degC
        Unit: T; Default: 0
    alpha_Br : float
        temperature coefficient for remanent flux density
        Default: 0
    Wlam : float
        lamination sheet width without insulation [m] (0 == not laminated)
        Unit: m; Default: 0; Minimum: 0
    BH_curve : ImportMatrix or None
        nonlinear B(H) curve (two columns matrix, H and B(H))
        Default: ImportMatrix()
    LossData : ImportMatrix or None
        specific loss data value triplets, i.e. B, f, P
        Unit: W/kg; Default: ImportMatrix()
    ModelBH : ModelBH or None
        a model of BH curve with an analytical expression
        Default: ModelBH()
    is_BH_extrapolate : bool
        True to use ModelBH to fit input data and extrapolate BH curve
        Default: False
    """

    mur_lin: float = Field(default=1, ge=0)
    """Relative magnetic permeability"""
    Brm20: float = Field(default=0, json_schema_extra={"unit": "T"})
    """magnet remanence induction at 20degC"""
    alpha_Br: float = 0
    """temperature coefficient for remanent flux density"""
    Wlam: float = Field(default=0, ge=0, json_schema_extra={"unit": "m"})
    """lamination sheet width without insulation [m] (0 == not laminated)"""
    BH_curve: ImportMatrix = Field(default_factory=lambda: ImportMatrix())
    """nonlinear B(H) curve (two columns matrix, H and B(H))"""
    LossData: ImportMatrix = Field(
        default_factory=lambda: ImportMatrix(), json_schema_extra={"unit": "W/kg"}
    )
    """specific loss data value triplets, i.e. B, f, P"""
    ModelBH: _field_type_ModelBH = Field(default_factory=lambda: _field_type_ModelBH())
    """a model of BH curve with an analytical expression"""
    is_BH_extrapolate: bool = False
    """True to use ModelBH to fit input data and extrapolate BH curve"""

    _package: ClassVar[str] = "Material"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Material.MatMagnetics.get_BH
    def get_BH(self) -> np.ndarray | None:
        """Return the B(H) curve of the material according to the Import object.
        If there is no B(H) curve linear data are computed from mur_lin.

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        if self.BH_curve is not None:
            BH = self.BH_curve.get_data()

            if len(BH.shape) != 2:
                raise BHShapeError(
                    "BH must be a two colums matrix: H and B(H). Return shape: "
                    + str(BH.shape)
                )
            if BH.shape[1] != 2:
                raise BHShapeError(
                    "BH must be a two colums matrix: H and B(H). Return shape: "
                    + str(BH.shape)
                )

            if self.is_BH_extrapolate:
                BH = self.ModelBH.fit_model(BH=BH)

        else:
            BH = self.ModelBH.get_BH()

        if self.mur_lin is None and BH is None:
            raise BHShapeError("There are no BH data availible. Check input data.")

        return BH

    # Inlined from Methods.Material.MatMagnetics.get_Brm
    def get_Brm(self, T_op: float | None = None, T_ref: float = 20) -> float:
        """Get magnetic remanent flux density

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object
        T_op: float
            Material operational temperature [degC]
        T_ref: float
            Material reference temperature [degC]

        Returns
        -------
        Brm: float
            Magnetic remanent flux density

        """

        if T_op is None:
            T_op = T_ref

        # Get magnetic remanent flux density at 20 degC from excitation coercitivity
        if self.Brm20 is None:
            raise Exception("Cannot calculate Brm20 if Hc or mur_lin is None")
        else:
            Brm20 = self.Brm20

        # Update magnetic remanent flux density
        Brm = Brm20 * (1 + self.alpha_Br * (T_op - T_ref))

        return Brm

    # Inlined from Methods.Material.MatMagnetics.get_Hc
    def get_Hc(self, T_op: float | None = None, T_ref: float = 20) -> float:
        """Get magnetic excitation coercitivity

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object
        T_op: float
            Material operational temperature [degC]
        T_ref: float
            Material reference temperature [degC]

        Returns
        -------
        Hc: float
            Magnetic excitation coercitivity

        """

        if T_op is None:
            T_op = T_ref

        # Calculate magnetic coercitivity at 20 degC from remanent flux density
        if self.Brm20 is None or self.mur_lin is None:
            raise Exception("Cannot calculate Hc if Brm20 or mur_lin is None")

        # Magnet coercitivity
        Hc20 = self.Brm20 / (4 * np.pi * 1e-7 * self.mur_lin)

        # Update magnetic coercitivity
        Hc = Hc20 * (1 + self.alpha_Br * (T_op - T_ref))

        return Hc

    # Inlined from Methods.Material.MatMagnetics.plot_BH
    def plot_BH(
        self,
        fig: Figure | None = None,
        grid: bool = True,
        color: str = "r",
        is_show_fig: bool = True,
    ) -> Figure:
        """Plot the curve B(H) at the specified frequency

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object
        fig :
            if None, open a new fig and plot, else add to the gcf (Default value = None)

        Returns
        -------
        None
        """
        (fig, axes, patch_leg, label_leg) = init_fig(fig)

        BH = self.get_BH()

        if BH is not None:
            axes.plot(BH[:, 0], BH[:, 1], color=color)
            axes.grid(visible=True)  # param "b" of grid was removed in MPL 3.7
            axes.set_xlabel("H [A/m]")
            axes.set_ylabel("B [T]")
            axes.set_title("B(H) curve")
            if is_show_fig:
                fig.show()

        return fig
