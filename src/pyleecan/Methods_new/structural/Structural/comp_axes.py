from ....classes_common.parents import container_or_parent
from ....classes_common.errors import FieldMissingError
from ...simulation.Input import InputError
from ....Classes_pydantic.output.out_struct import OutStruct
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.output.output import Output


def comp_axes(self, output: Output | None = None) -> None:
    """Compute axes used for the Structural module

    Parameters
    ----------
    self : Structural
        a Structural object
    output : Output, optional
        an Output object to update (default: the parent of the simulation)
    """
    output = container_or_parent(self, output, "output", depth=2)
    if output is None and container_or_parent(self, None, "simu") is None:
        raise InputError("The Structural object must be in a Simulation object to run")
    if output is None:
        raise InputError("The Simulation object must be in an Output object to run")

    # setup OutStruct if None
    if output.struct is None:
        output.struct = OutStruct()

    output.struct.axes_dict = dict()

    if output.geo.axes_dict is None:
        raise FieldMissingError("OutGeo.axes_dict is None: the geometry axes are not computed")
    for key, val in output.geo.axes_dict.items():
        output.struct.axes_dict[key] = val
