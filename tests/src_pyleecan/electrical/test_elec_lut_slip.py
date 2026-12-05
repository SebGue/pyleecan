"""ElecLUTslip: the parameters of the equivalent circuit of a SCIM taken from its look-up table (the table itself in
tests/validation: test_eec_elut_scim, test_em_scim_006).
"""

import pytest

from pyleecan import load_machine
from pyleecan._core.errors import FieldMissingError
from pyleecan.electrical import EEC_PMSM, EEC_SCIM, ElecLUTslip
from pyleecan.output import LUTslip


def test_LUT_required():
    """No table: the model says what to give."""
    with pytest.raises(FieldMissingError, match="ElecLUTslip.LUT_enforced"):
        ElecLUTslip().set_eec_parameters(EEC_SCIM(), machine=load_machine("SCIM_006"))


def test_eec_class():
    with pytest.raises(ValueError, match="EEC_SCIM, not EEC_PMSM"):
        ElecLUTslip(LUT_enforced=LUTslip()).set_eec_parameters(
            EEC_PMSM(), machine=load_machine("SCIM_006")
        )
