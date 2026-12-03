"""SliceModel: slices computed by the magnetic model."""

import numpy as np
import pytest

from pyleecan._core.errors import InputError
from pyleecan.simulation.slice_model import SliceModel


def test_slices_not_set():
    with pytest.raises(InputError, match="The slices are not set"):
        SliceModel().get_data()
    model = SliceModel(
        L=1,
        z_list=[-0.5, 0.5],
        angle_rotor=np.zeros(2),
        angle_stator=np.zeros(2),
        is_step=False,
        is_skew=False,
    )
    assert model.get_data().unique_indices == [0]
