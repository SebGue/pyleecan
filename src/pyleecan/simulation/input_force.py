from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic import Field

from pyleecan.import_data.import_vector_field import ImportVectorField
from pyleecan.simulation.input import Input

if TYPE_CHECKING:
    from pyleecan.output.output import Output
    from pyleecan.simulation.simulation import Simulation


class InputForce(Input):
    """Input to start with the structural one

    Attributes
    ----------
    P : ImportVectorField or None
        Magnetic air-gap surface force
        Unit: N.m^2; Default: None
    """

    P: ImportVectorField | None = Field(
        default=None, json_schema_extra={"unit": "N.m^2"}
    )
    """Magnetic air-gap surface force"""

    # Inlined from Methods.Simulation.InputForce.gen_input
    def gen_input(self, *, simu: Simulation, output: Output) -> None:
        """Generate the input for the structural module (skip force computation)

        Parameters
        ----------
        self : InputForce
            An InputForce object
        simu : Simulation
            Simulation holding the input
        output : Output
            Output of the simulation
        """

        raise NotImplementedError(
            "InputForce does not work (nor in v1): its fields are not the ones it reads"
        )
