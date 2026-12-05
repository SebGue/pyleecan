"""DataPattern."""

import numpy as np

from pyleecan.scidatatool.data_pattern import DataPattern


def test_pattern_without_rebuild_indices():
    """No indices: nothing to rebuild (the axis had two dimensions)."""
    axis = DataPattern(
        name="z", unit="m", values=np.array([0.0, 0.5]), unique_indices=[0, 1]
    )
    assert axis.get_values().tolist() == [0, 0.5]
