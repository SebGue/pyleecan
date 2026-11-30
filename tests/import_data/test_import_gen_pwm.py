# v2
from os import mkdir
from os.path import isdir, join

import matplotlib.pyplot as plt
import pytest

from pyleecan.Classes_pydantic.import_data.import_gen_pwm import ImportGenPWM
from Tests.New._test_paths import save_plot_path as save_path

save_path = join(save_path, "Import")
if not isdir(save_path):
    mkdir(save_path)


@pytest.mark.long_5s
@pytest.mark.long_1m
def testSPWM(is_save_fig=False):
    """Check"""
    # fs, duration, f,fmax,fmode, fswimode,fswi, fswi_max,typePWM, Vdc1, U0, type_carrier
    for ii in range(2):
        for jj in range(5):
            for hh in range(4):
                test_obj = ImportGenPWM(
                    fs=96000 / 100,
                    duration=2,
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
                            save_path,
                            "test_ImportGenPWM_"
                            + str(ii)
                            + "_"
                            + str(jj)
                            + "_"
                            + str(hh)
                            + "_SPWM.png",
                        )
                    )


@pytest.mark.long_5s
def testDPWM(is_save_fig=False):
    """Check"""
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
            fig.savefig(join(save_path, "test_ImportGenPWM_" + str(ii) + ".png"))


if __name__ == "__main__":
    # testDPWM()
    testSPWM()
