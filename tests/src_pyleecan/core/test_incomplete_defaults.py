"""Fields which no longer accept None: their default, also for the None of a v1 file."""

import pytest

from pyleecan import load
from pyleecan.simulation.input import CURRENT_DIR_REF, PHASE_DIR_REF, ROT_DIR_REF

CASES = [
    ("EEC_PMSM", "Tsta", 20),
    ("EEC_PMSM", "Trot", 20),
    ("InputVoltage", "rot_dir", ROT_DIR_REF),
    ("InputCurrent", "phase_dir", PHASE_DIR_REF),
    ("InputCurrent", "current_dir", CURRENT_DIR_REF),
    ("InputCurrent", "angle_rotor_initial", 0),
    ("OPMatrix", "is_output_power", True),
    ("MagFEMM", "file_name", ""),
    ("OutMag", "Tem_norm", 0.001),
    ("OutMag", "Phi_wind", {}),
    ("OutMag", "Phi_wind_slice", {}),
    ("LossModel", "coeff_dict", {}),
    ("OutLossModel", "coeff_dict", {}),
    ("OutMagFEMM", "FEMM_dict", {}),
    ("OutMagElmer", "FEA_dict", {}),
    ("OutMech", "FEA_dict", {}),
    ("OPMatrix", "col_names", []),
]
"""(class, field, default)"""


@pytest.mark.parametrize("name, field, default", CASES)
def test_default_not_none(name, field, default):
    """The default is a value, and the None of a file (v1) loads as this default."""
    from pyleecan._core.class_lookup import import_class

    cls = import_class(name)
    assert cls.model_fields[field].get_default(call_default_factory=True) == default
    obj = load({"__class__": name, field: None})
    assert getattr(obj, field) == default


def test_out_mech_meshsolution():
    """No mechanical mesh solution before it is computed, as the other outputs."""
    from pyleecan.output.out_mech import OutMech

    assert OutMech().meshsolution is None
