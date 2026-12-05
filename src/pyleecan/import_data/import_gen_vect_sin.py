"""To generate a Sinus vector."""

from __future__ import annotations

import numpy as np
from pydantic import Field

from pyleecan.import_data.import_matrix import ImportMatrix


class ImportGenVectSin(ImportMatrix):
    """To generate a Sinus vector

    Attributes
    ----------
    f : float, unit Hz, default 100, minimum 0
        Frequency of the sinus to generate
    A : float, default 1
        Amplitude of the sinus to generate
    Phi : float, default 0, minimum -6.29, maximum 6.29
        Phase of the sinus to generate
    N : int, default 1024, minimum 0
        Length of the vector to generate
    Tf : float, unit s, default 1, minimum 0
        End time of the sinus generation
    """

    f: float = Field(default=100, ge=0, json_schema_extra={"unit": "Hz"})
    """Frequency of the sinus to generate"""
    A: float = 1
    """Amplitude of the sinus to generate"""
    Phi: float = Field(default=0, ge=-6.29, le=6.29)
    """Phase of the sinus to generate"""
    N: int = Field(default=1024, ge=0)
    """Length of the vector to generate"""
    Tf: float = Field(default=1, ge=0, json_schema_extra={"unit": "s"})
    """End time of the sinus generation"""

    def get_data(self) -> np.ndarray:
        """Generate the sinus vector

        Parameters
        ----------
        self : ImportGenVectSin
            An ImportGenVectSin object

        Returns
        -------
        vect: ndarray
            The generated sinus vector

        """

        time = np.linspace(start=0, stop=self.Tf, num=self.N, endpoint=False)

        vect = self.A * np.sin(2 * np.pi * self.f * time + self.Phi)
        return self.edit_matrix(vect)
