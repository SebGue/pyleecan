"""Units of the values shown in the GUI (the objects are in SI units)."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Unit:
    """Units of the lengths and surfaces."""

    unit_m: int = 0
    """0: use m, 1: use mm"""
    unit_rad: int = 0
    """0: use rad, 1: use deg"""
    unit_m2: int = 0
    """0: use m^2, 1: use mm^2"""

    def get_m(self, value: float) -> float | None:
        """Convert the value the correct m unit (to display in GUI).

        Parameters
        ----------
        value : float
            Value to convert

        Returns
        -------
        value : float
            Converted value in the current unit

        """
        if value is None:
            return None
        if self.unit_m == 1:  # Convert to mm
            return value * 1000
        else:
            return value

    def get_m2(self, value: float) -> float | None:
        """Convert the value the correct m² unit (to display in GUI).

        Parameters
        ----------
        value : float
            Value to convert

        Returns
        -------
        value : float
            Value in the current unit
        """
        if value is None:
            return None
        if self.unit_m2 == 1:  # Convert to mm^2
            return value * 1000000
        else:
            return value

    def get_m2_name(self) -> str:
        """Return the name of the current area unit.

        Returns
        -------
        unit_name : str
            Name of the current unit
        """
        if self.unit_m2 == 1:
            return "mm²"
        else:
            return "m²"

    def get_m_name(self) -> str:
        """Return the name of the length unit ([m] by default).

        Returns
        -------
        unit_name: str
            Name of the current unit
        """
        if self.unit_m == 1:
            return "mm"
        else:
            return "m"

    def set_m(self, value: float) -> float:
        """Convert the value the correct m unit (to set in the object in m).

        Parameters
        ----------
        value : float
            Value to convert

        Returns
        -------
        value: float
            value converted in [m]
        """
        if self.unit_m == 1:  # Convert to mm
            return value / 1000
        else:
            return value

    def set_m2(self, value: float) -> float:
        """Convert the value the correct m² unit (to set in the object in m²).

        Parameters
        ----------
        value : float
            Value to convert

        Returns
        -------
        value : float
            value converted in [m²]
        """
        if self.unit_m2 == 1:  # Convert to mm²
            return value / 1000000
        else:
            return value


@dataclass
class GUIOption:
    """Options of the GUI (``pyleecan.gui.gui_option``)."""

    unit: Unit = field(default_factory=Unit)
    """Unit options"""
