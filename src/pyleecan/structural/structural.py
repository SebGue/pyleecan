from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.output.out_struct import OutStruct

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class Structural(PyleecanModel):
    """Structural module abstract object

    Attributes
    ----------
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Structural"
    """

    logger_name: str = "Pyleecan.Structural"
    """Name of the logger to use"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def force(self) -> Any: ...

        def init_mechanical_model(self, *args: Any, **kwargs: Any) -> None: ...

    # Inlined from Methods.Simulation.Structural.comp_axes
    def comp_axes(self, output: Output) -> None:
        """Compute axes used for the Structural module

        Parameters
        ----------
        self : Structural
            a Structural object
        output : Output
            an Output object to update
        """

        # setup OutStruct if None
        if output.struct is None:
            output.struct = OutStruct()

        output.struct.axes_dict = {}

        if output.geo.axes_dict is None:
            raise FieldMissingError(
                "OutGeo.axes_dict is None: the geometry axes are not computed"
            )
        for key, val in output.geo.axes_dict.items():
            output.struct.axes_dict[key] = val

    # Inlined from Methods.Simulation.Structural.run
    def run(self, *, output: Output) -> None:
        """Run the Structural module

        Parameters
        ----------
        output : Output
            Output of the simulation
        """

        self.comp_axes(output)

        group = self.force.group  # Magnetic force target

        # Init model, generate or import mechanical mesh
        self.init_mechanical_model(output, group)

        # Compute the magnetic force according to the Force model
        self.force.comp_force(output)
