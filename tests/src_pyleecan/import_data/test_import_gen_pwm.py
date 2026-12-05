from pyleecan import load
from os.path import join

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pyleecan.import_data.import_gen_pwm import ImportGenPWM


def testSPWM(tmp_path, is_save_fig=False):
    """Every mode of frequency, of switching frequency and of carrier: voltages of a three-phase
    inverter (levels of Vdc1 / 3, sum of the phases 0)."""
    # fs, duration, f,fmax,fmode, fswimode,fswi, fswi_max,typePWM, Vdc1, U0, type_carrier
    for ii in range(2):
        for jj in range(5):
            for hh in range(4):
                test_obj = ImportGenPWM(
                    fs=96000 / 100,
                    duration=0.5,  # The modes are tested (2 s in v1)
                    f=1,
                    fmax=5,
                    fmode=ii,
                    fswimode=jj,
                    fswi=5,
                    fswi_max=15,
                    typePWM=8,
                    Vdc1=2,
                    U0=0.70,
                    type_carrier=hh,
                    var_amp=20,
                    qs=3,
                    current_dir=-1,
                    phase_dir=-1,
                    Phi0=0,
                )
                # Generate the signal
                Uabc, Vas, _, carrier, time = test_obj.get_data()
                assert (
                    Uabc.shape == (time.size, 3)
                    and Vas.shape == carrier.shape == time.shape
                )
                levels = Uabc / (2 / 3)  # Vdc1 / 3
                np.testing.assert_allclose(levels, np.round(levels), atol=1e-9)
                np.testing.assert_allclose(Uabc.sum(axis=1), 0, atol=1e-9)

                # print(f"{ii}/1, {jj}/4, {hh}/3")

                if is_save_fig:
                    # Plot/save the result
                    plt.close("all")
                    plt.plot(time, Uabc[:, 1])
                    plt.plot(time, Vas)
                    plt.plot(time, carrier)
                    fig = plt.gcf()
                    fig.savefig(
                        join(
                            tmp_path,
                            "test_ImportGenPWM_"
                            + str(ii)
                            + "_"
                            + str(jj)
                            + "_"
                            + str(hh)
                            + "_SPWM.png",
                        )
                    )


def testDPWM(tmp_path, is_save_fig=False):
    """Check."""
    for ii in range(9):
        # fs, duration, f,fmax,fmode, fswimode,fswi, fswi_max,typePWM, Vdc1, U0, type_carrier
        test_obj = ImportGenPWM(
            fs=96000 / 100,
            duration=2,
            f=1,
            fmax=5,
            fmode=0,
            fswimode=0,
            fswi=10,
            fswi_max=30,
            typePWM=ii,
            Vdc1=2,
            U0=0.70,
            type_carrier=0,
            qs=3,
            current_dir=-1,
            phase_dir=-1,
            Phi0=0,
        )
        # Generate the signal
        Uabc, Vas, _, carrier, time = test_obj.get_data()

        # print(f"{ii}/8")

        if is_save_fig:
            # Plot/save the result
            plt.close("all")
            plt.plot(time, Uabc[:, 1])
            plt.plot(time, Vas)
            plt.plot(time, carrier)
            fig = plt.gcf()
            fig.savefig(join(tmp_path, "test_ImportGenPWM_" + str(ii) + ".png"))


def test_Vdc1_default():
    """A None of a file (v1) loads as the default DC bus voltage."""
    assert load({"__class__": "ImportGenPWM", "Vdc1": None}).Vdc1 == 2
