"""FieldMissingError: shared error of the methods using a field that defaults to None (Step 14)."""


import pytest



def test_field_missing_error_raised_by_a_method():
    from pyleecan._core.errors import FieldMissingError
    from pyleecan.force.force_mt import ForceMT
    from pyleecan.output.output import Output

    output = Output()
    assert output.force.AGSF is None
    with pytest.raises(FieldMissingError, match="OutForce.AGSF is None"):
        ForceMT(Rsbo_enforced_transfer=0.1).comp_AGSF_transfer(output)
