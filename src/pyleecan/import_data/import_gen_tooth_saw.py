"""To generate a toothsaw vector."""

from __future__ import annotations

import numpy as np
from pydantic import Field

from pyleecan.import_data.import_matrix import ImportMatrix


class ImportGenToothSaw(ImportMatrix):
    """To generate a toothsaw vector.

    Attributes
    ----------
    type_signal : int, default 0, minimum 0, maximum 2
        0: Forward toothsaw, 1: Backwards toothsaw, 2: symmetrical toothsaw
    f : float, default 100, minimum 0
        Frequency of the signal to generate [Hz]
    A : float, default 1
        Amplitude of the signal to generate
    N : int, default 1024, minimum 0
        Length of the signal to generate
    Tf : float, default 1, minimum 0
        End time of the signal generation [s]
    Dt : float, default 0
        Time offset [s]
    """

    type_signal: int = Field(default=0, ge=0, le=2)
    """0: Forward toothsaw, 1: Backwards toothsaw, 2: symmetrical toothsaw"""
    f: float = Field(default=100, ge=0)
    """Frequency of the signal to generate [Hz]"""
    A: float = 1
    """Amplitude of the signal to generate"""
    N: int = Field(default=1024, ge=0)
    """Length of the signal to generate"""
    Tf: float = Field(default=1, ge=0)
    """End time of the signal generation [s]"""
    Dt: float = 0
    """Time offset [s]"""

    def get_data(self) -> np.ndarray:
        """Generate the toothsaw vector.

        Parameters
        ----------
        self : ImportGenToothSaw
            An ImportGenToothSaw object

        Returns
        -------
        vect: ndarray
            The generated toothsaw vector

        """

        time = np.linspace(start=0, stop=self.Tf, num=self.N, endpoint=False)

        T = 1 / self.f
        time = (time + self.Dt) % T

        if self.type_signal == 0:  # forward toothsaw carrier
            Y = (
                np.where(time <= 0.5 * T, 1, 0) * time
                + np.where(time > 0.5 * T, 1, 0) * (time - T)
            ) / (0.5 * T)
        elif self.type_signal == 1:  # backwards toothsaw carrier
            Y = -(
                np.where(time <= 0.5 * T, 1, 0) * time
                + np.where(time > 0.5 * T, 1, 0) * (time - T)
            ) / (0.5 * T)
        elif self.type_signal == 2:  # symmetrical toothsaw carrier
            t1 = T / 4
            t2 = T - t1
            Y = (
                np.where(time <= t1, 1, 0) * time / t1
                + np.where(time > t1, 1, 0)
                * np.where(time < t2, 1, 0)
                * (-time + 0.5 * T)
                / (-t1 + 0.5 * T)
                + np.where(time >= t2, 1, 0) * (time - T) / (T - t2)
            )

        return self.edit_matrix(self.A * Y)
