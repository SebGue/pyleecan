# Experimental pydantic model generated from Generator/ClassesRef/Post/PostLUT.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

import os
from typing import TYPE_CHECKING, ClassVar

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan.output.out_elec import OutElec
from pyleecan.output.out_force import OutForce
from pyleecan.output.out_loss import OutLoss
from pyleecan.output.out_mag import OutMag
from pyleecan.output.out_struct import OutStruct
from pyleecan.post.post_method import PostMethod

if TYPE_CHECKING:
    from pyleecan.output.lut import LUT


class PostLUT(PostMethod):
    """Class to generate a LUT after the corresponding simulation

    Attributes
    ----------
    is_save_LUT : bool
        True to save LUT in PostLUT
        Default: True
    file_name : str
        File name of the file created if is_save_LUT is True
        Default: "LUT"
    """

    is_save_LUT: bool = True
    """True to save LUT in PostLUT"""
    file_name: str = "LUT"
    """File name of the file created if is_save_LUT is True"""

    _package: ClassVar[str] = "Post"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Post.PostLUT.run
    def run(self, LUT: LUT) -> None:
        """PostProcessing to clean a LUT from un-necessary output
        after the corresponding simulation

        Parameters
        ----------
        self : PostLUT
            A PostLUT object
        LUT: LUT
            LUT object coming from LUT calculation workflow to cleanup
        """

        if LUT.simu is None or LUT.simu.var_simu is None:
            raise FieldMissingError(
                "LUT.simu.var_simu is None: the LUT has no multi-simulation"
            )
        assert LUT.simu.var_simu.is_keep_all_output is True

        # Clean all reference Output (only use output_list)
        LUT.elec = OutElec()
        LUT.mag = OutMag()
        LUT.struct = OutStruct()
        LUT.force = OutForce()
        LUT.loss = OutLoss()

        # Clean all un-necessary data from output_list
        for out in LUT.output_list:
            # out.elec is not cleaned
            out.mag.clean(clean_level=5)
            out.struct = OutStruct()
            out.force = OutForce()
            # out.loss = None

        # Save/Store LUT object
        if self.is_save_LUT:
            save_path = os.path.join(LUT.get_path_result(), self.file_name)
            get_logger(self).info("Saving LUT at: " + save_path)
            LUT.save(save_path=save_path)
