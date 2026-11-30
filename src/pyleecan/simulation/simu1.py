# v2
# Experimental pydantic model generated from Generator/ClassesRef/Simulation/Simu1.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pyleecan.classes_common.errors import InputError
from pyleecan.classes_common.logger_context import get_logger
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.electrical.electrical import Electrical
from pyleecan.Classes_pydantic.force.force import Force
from pyleecan.Classes_pydantic.loss.loss import Loss
from pyleecan.Classes_pydantic.magnetics.magnetics import Magnetics
from pyleecan.Classes_pydantic.simulation.simulation import Simulation
from pyleecan.Classes_pydantic.structural.structural import Structural

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.output.output import Output


class Simu1(Simulation):
    """Five sequential weak coupling multi physics simulation

    Attributes
    ----------
    elec : Electrical or None
        Electrical module
        Default: None
    mag : Magnetics or None
        Magnetic module
        Default: None
    struct : Structural or None
        Structural module
        Default: None
    force : Force or None
        Force moduale
        Default: None
    loss : Loss or None
        Loss moduale
        Default: None
    """

    elec: Electrical | None = None
    """Electrical module"""
    mag: Magnetics | None = None
    """Magnetic module"""
    struct: Structural | None = None
    """Structural module"""
    force: Force | None = None
    """Force moduale"""
    loss: Loss | None = None
    """Loss moduale"""

    _package: ClassVar[str] = "Simulation"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Simulation.Simu1.run_single
    def run_single(self, output: Output | None = None) -> None:
        """Run the simulation

        Parameters
        ----------
        self : Simu1
            A Simu1 object
        output : Output, optional
            Output of the simulation (default: the parent)

        """
        output = container_or_parent(self, output, "output")
        logger = get_logger(self)

        if output is None:
            raise InputError("ERROR: Simulation object must be inside an Output object")
        output.geo = self.machine.comp_output_geo()

        # Init the input of the first module
        self.input.gen_input(simu=self, output=output)

        # Run the modules
        if self.elec is not None:
            self.elec.run(output=output)
        if self.mag is not None:
            self.mag.run(output=output)

        if self.force is not None:
            self.force.run(output=output)
        # if self.HT is not None:
        #     self.HT.run()
        if self.struct is not None:
            self.struct.run(output=output)
        # if self.ac is not None:
        #     self.ac.run()

        if self.loss is not None:
            self.loss.run(output=output)
        # Running postprocessings

        if self.postproc_list:
            logger.info("Running simulation postprocessings...")
            for postproc in self.postproc_list:
                postproc.run(output)
