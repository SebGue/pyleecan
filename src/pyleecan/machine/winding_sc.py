# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/WindingSC.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import numpy as np

from pyleecan.classes_common.errors import WindingError, WindingT10DefQsError
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.Classes_pydantic.machine.winding import Winding

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.machine.lamination import Lamination


class WindingSC(Winding):
    """short-circuit winding (e.g. squirrel cage type)

    Attributes
    ----------
    """

    NAME: ClassVar = "short-circuit"

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.WindingSC.comp_connection_mat
    # TODO: update docstring -> there should not be elementary circuits since
    #       every bar could have its own unique current
    def comp_connection_mat(
        self, Zs: int | None = None, p: int | None = None, lam: Lamination | None = None
    ):
        """Compute the Winding Matrix (for winding type 10)
        type 10 : Squirrel cage Winding (elementary circuit loop involving bar n°1
        and bar n°Zr for alphar0_rad=0) (Nlay_rad=Nlay_tan=1)

        Parameters
        ----------
        self : Winding
            A: Winding object
        Zs : int
            Number of Slot (Integer >0)
        p : int
            Number of pole pairs (Integer >0)
        lam : Lamination, optional
            Lamination holding the winding (default: the parent)

        Returns
        -------
        numpy.ndarray
            Winding Matrix (Nlay_rad, Nlay_tan, Zs, qs)

        Raises
        ------
        WindingT10DefQsError
            qs must be equal to Zs

        """
        lam = container_or_parent(self, lam, "lam")
        if Zs is None:
            if lam is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object."
                )

            if lam.slot is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object with Slot."
                )

            Zs = lam.slot.Zs

        if p is None:
            if lam is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object."
                )

            p = lam.get_pole_pair_number()

        assert Zs > 0, "Zs must be >0"
        assert Zs % 1 == 0, "Zs must be an integer"

        if self.qs != Zs:
            raise WindingT10DefQsError(
                "wrong winding definition, you must have qs = Zs !"
            )

        wind_mat = np.zeros((1, 1, Zs, self.qs))

        for ii in range(Zs):
            # phase n°ii
            # wind_mat[0, 0, ii, ii] = -1 # there are only positive 'windings' for now
            # wind_mat[0, 0, (ii - 1) % Zs, ii] = 1
            wind_mat[0, 0, ii, ii] = 1

        # Set default values
        if self.is_reverse_wind is None:
            self.is_reverse_wind = False
        if self.Nslot_shift_wind is None:
            self.Nslot_shift_wind = 0
        # Apply the transformations
        if self.is_reverse_wind:
            wind_mat = self.reverse_wind_mat(wind_mat)
        if self.Nslot_shift_wind != 0:
            wind_mat = self.shift_wind_mat(wind_mat, self.Nslot_shift_wind)

        return wind_mat

    # Inlined from Methods.Machine.WindingSC.comp_periodicity
    def comp_periodicity(
        self, lam: Lamination | None = None
    ) -> tuple[int | None, bool]:
        """Computes the winding matrix (anti-)periodicity

        Parameters
        ----------
        self : WindingSC
            A WindingSC object
        lam : Lamination, optional
            Lamination holding the winding (default: the parent)

        Returns
        -------
        per_a: int
            Number of spatial periods of the winding
        is_aper_a: bool
            True if the winding is anti-periodic over space

        """
        lam = container_or_parent(self, lam, "lam")

        lamination = lam

        if lamination is not None:
            # Call comp_periodicity of Lamination class since squirrel cage periodicity
            # depends on lamination properties: number of pole pairs and number of slots
            per_a, is_aper_a = Lamination.comp_periodicity_spatial(lamination)

            if is_aper_a and per_a is not None:
                # Multiply periodicity by 2 to be compliant with Winding.comp_periodicity()
                per_a = int(2 * per_a)

            return per_a, is_aper_a

        else:
            return None, False

    # Inlined from Methods.Machine.WindingSC.get_dim_wind
    def get_dim_wind(self, lam: Lamination | None = None):
        """Get the two first dimension of the winding matrix

        Parameters
        ----------
        self : Winding
            A Winding object
        lam : Lamination, optional
            Lamination holding the winding (default: the parent)

        Returns
        -------
        (Nrad, Ntan): tuple
            Number of layer in radial and tangential direction

        """

        return (1, 1)
