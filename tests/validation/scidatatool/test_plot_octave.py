# v2
from os.path import join

import numpy as np
import pytest
from numpy.random import default_rng

from pyleecan.Classes_pydantic.scidatatool.data_1d import Data1D
from pyleecan.Classes_pydantic.scidatatool.data_freq import DataFreq
from pyleecan.Classes_pydantic.scidatatool.norm_ref import NormRef as Norm_ref
from Tests.New._test_paths import TEST_DATA_DIR
from Tests.New._test_paths import save_validation_path


@pytest.mark.scidatatool
def test_plot_octave():

    # Load data
    spec_data = np.load(join(TEST_DATA_DIR, "pinknoise_third_oct.npy"))

    # Define axis objects
    frequency = Data1D(
        name="freqs",
        unit="Hz",
        values=spec_data[1, :],
    )

    third_spec = DataFreq(
        name="Pink noise",
        symbol="x",
        axes=[frequency],
        values=spec_data[0, :],
        unit="Pa",
        normalizations={"ref": Norm_ref(ref=2e-5)},
    )

    rng = default_rng()
    third_spec_1 = DataFreq(
        name="Signal 2",
        symbol="x",
        axes=[frequency],
        values=rng.standard_normal(28) * 0.006,
        unit="Pa",
        normalizations={"ref": Norm_ref(ref=2e-5)},
    )
    third_spec_2 = DataFreq(
        name="Signal 3",
        symbol="x",
        axes=[frequency],
        values=rng.standard_normal(28) * 0.006,
        unit="Pa",
        normalizations={"ref": Norm_ref(ref=2e-5)},
    )
    third_spec.plot_2D_Data(
        "freqs",
        unit="dB",
        type_plot="octave",
        data_list=[third_spec_1, third_spec_2],
        is_show_fig=False,
        save_path=join(save_validation_path, "plot_2D_octave.png"),
    )


if __name__ == "__main__":
    test_plot_octave()
