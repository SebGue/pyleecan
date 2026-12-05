"""Result of a use case: the output of its simulation, the values asked, the comparison with the references."""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
from pydantic import Field

from pyleecan.output.output import Output
from pyleecan.use_case.reference import Reference, relative_error
from pyleecan.use_case.utils.paths import get_path
from pyleecan._core.pyleecan_model import PyleecanModel


class UseCaseResult(PyleecanModel):
    """Result of a use case: the output of its simulation, the values asked, the comparison with the references

    Attributes
    ----------
    name : str
        Name of the use case
        Default: ""
    fidelity : str
        Fidelity of the run ("full", "fast")
        Default: "full"
    variants : list
        Labels of the variants compared, in the order of the outputs; [] without comparison
        Default: []
    output : Output or None
        Output of the simulation (an XOutput for several operating points or variants, a LUTdq for a look-up table)
        Default: None
    values : dict
        Values asked, by name (numbers, arrays, objects)
        Default: {}
    references : list
        Expected values of the fidelity of the run
        Default: []
    """

    name: str = ""
    """Name of the use case"""
    fidelity: Literal["full", "fast"] = "full"
    """Fidelity of the run ("full", "fast")"""
    variants: list[str] = Field(default_factory=list)
    """Labels of the variants compared, in the order of the outputs; [] without comparison"""
    output: Output | None = None
    """Output of the simulation (an XOutput for several operating points or variants, a LUTdq for a look-up table)"""
    values: dict[str, Any] = Field(default_factory=dict)
    """Values asked, by name (numbers, arrays, objects)"""
    references: list[Reference] = Field(default_factory=list)
    """Expected values of the fidelity of the run"""

    def check(self) -> None:
        """Raise an AssertionError listing the values which are not the expected ones

        Parameters
        ----------
        self : UseCaseResult
            a UseCaseResult object
        """
        failures = [
            f"{ref.name}: relative error {ref.error(get_path(self.values, ref.name)):.3g}"
            f" (rtol {ref.rtol:g}, atol {ref.atol:g}; {ref.source or 'no source'})"
            for ref in self.references
            if not ref.is_close(get_path(self.values, ref.name))
        ]
        if failures:
            raise AssertionError(
                f"{self.name} ({self.fidelity}): " + "; ".join(failures)
            )

    def compare(self, other: UseCaseResult | None = None) -> dict[str, float]:
        """Largest relative differences with the references, or with the values of another result

        Parameters
        ----------
        self : UseCaseResult
            a UseCaseResult object
        other : UseCaseResult or None
            Result compared (the numerical values of both); None: the references

        Returns
        -------
        errors : dict
            Largest relative difference by name of value
        """
        if other is None:
            return {
                ref.name: ref.error(get_path(self.values, ref.name))
                for ref in self.references
            }
        return {
            name: relative_error(value, other.values[name])
            for name, value in self.values.items()
            if name in other.values
            and _is_numeric(value)
            and _is_numeric(other.values[name])
            and np.shape(value) == np.shape(other.values[name])
        }


def _is_numeric(value) -> bool:
    """True for a number or an array of numbers"""
    return np.asarray(value).dtype.kind in "biuf"
