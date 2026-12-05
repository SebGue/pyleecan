import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _(mo):
    mo.md(r"""
    # Maximum Torque Per Ampere of a PMSM

    The MTPA of the Toyota Prius in two use cases:

    1. **`UseCaseLUTdq`**: the look-up table of the machine, one magnetic simulation (FEMM) per (Id, Iq) of a grid
       of currents: flux linkages, inductances, torque.
    2. **`UseCaseMTPA`**: at each speed and load rate, the dq currents giving the largest torque within the voltage
       and current limits, searched in the table, then the electrical model of the table at these points.

    A use case is called at a fidelity: `"full"` (the settings of the study, minutes with FEMM) or `"fast"` (a coarse
    grid, fewer time steps and speeds, to check the workflow). Run it from the terminal with
    `uv run --group notebook marimo edit tutorials/tuto_mtpa_pmsm.py`.
    """)
    return


@app.cell
def _():
    from multiprocessing import cpu_count

    import matplotlib.pyplot as plt
    import numpy as np

    from pyleecan import USER_DIR, load_machine
    from pyleecan.machine import MachineIPMSM
    from pyleecan.use_case import UseCaseLUTdq, UseCaseMTPA

    return (
        MachineIPMSM,
        UseCaseLUTdq,
        UseCaseMTPA,
        USER_DIR,
        cpu_count,
        load_machine,
        np,
        plt,
    )


@app.cell
def _(mo):
    mo.md(r"""
    ## The machine
    """)
    return


@app.cell
def _(MachineIPMSM, load_machine, plt):
    machine = load_machine("Toyota_Prius", MachineIPMSM)  # The class types the machine
    fig_machine, ax_machine = plt.subplots(figsize=(6, 6))
    machine.plot(fig=fig_machine, ax=ax_machine, is_show_fig=False)
    ax_machine
    return (machine,)


@app.cell
def _(mo):
    mo.md(r"""
    ## The limits of the drive

    A maximum RMS phase voltage, and a maximum current density in the stator conductors, which gives the maximum
    RMS phase current (density × conductor area of a parallel path × number of parallel paths).
    """)
    return


@app.cell
def _(machine, mo):
    Urms_max = 400  # [Vrms]
    Jrms_max = 30e6  # [A/m2]
    winding = machine.stator.winding
    Irms_max = Jrms_max * winding.conductor.comp_surface_active() * winding.Npcp
    mo.md(
        f"Urms_max = **{Urms_max} Vrms**, Jrms_max = **{Jrms_max / 1e6:g} A/mm²**, so Irms_max = "
        f"**{Irms_max:.1f} Arms**"
    )
    return Irms_max, Jrms_max, Urms_max


@app.cell
def _(mo):
    mo.md(r"""
    ## The use cases

    The table covers the currents of the MTPA: Id from -Irms_max to 0 (flux weakening), Iq from 0 to Irms_max
    (motor). `fast` holds the changes of each use case at the fidelity "fast". The table is saved in the folder of
    the user and loaded again on the next runs (`is_reuse_output`): delete the file to compute it again.
    """)
    return


@app.cell
def _(Irms_max, Jrms_max, USER_DIR, UseCaseLUTdq, UseCaseMTPA, Urms_max, cpu_count, np):
    LUT_case = UseCaseLUTdq(
        name="LUT_Prius",
        description="Look-up table of the Toyota Prius on a 5 x 5 grid of dq currents (FEMM)",
        machines=["Toyota_Prius"],
        Id_min=-Irms_max,
        Id_max=0,
        n_Id=5,
        Iq_min=0,
        Iq_max=Irms_max,
        n_Iq=5,
        Nt_tot=32,
        Na_tot=1600,
        nb_worker=max(1, cpu_count() // 2),
        fast={"n_Id": 3, "n_Iq": 3, "Nt_tot": 8},
        save_path=f"{USER_DIR}/tutorials/LUT_Prius.json",  # USER_DIR: a str
        is_reuse_output=True,
    )
    MTPA_case = UseCaseMTPA(
        name="MTPA_Prius",
        description="MTPA of the Toyota Prius from 50 to 8000 rpm, at 5 load rates",
        LUT=LUT_case,
        N0=np.linspace(50, 8000, 50),
        load_rate=np.linspace(0, 1, 5),
        Urms_max=Urms_max,
        Jrms_max=Jrms_max,
        fast={"N0": np.linspace(50, 8000, 10)},
    )
    return (MTPA_case,)


@app.cell
def _(mo):
    fidelity = mo.ui.dropdown(options=["fast", "full"], value="fast", label="Fidelity")
    run_button = mo.ui.run_button(label="Run the use cases")
    mo.hstack([fidelity, run_button], justify="start")
    return fidelity, run_button


@app.cell
def _(MTPA_case, fidelity, mo, run_button):
    mo.stop(
        not run_button.value,
        mo.md(
            "Choose the fidelity and press **Run the use cases** (FEMM computes the table first)."
        ),
    )
    result = MTPA_case(fidelity=fidelity.value)
    values = result.values
    return (values,)


@app.cell
def _(mo):
    mo.md(r"""
    ## Torque-speed curves
    """)
    return


@app.cell
def _(plt, values):
    fig_torque, ax_torque = plt.subplots()
    for i_load, load in enumerate(values["load_rate"][:, 0]):
        ax_torque.plot(
            values["N0"][i_load], values["Tem_av"][i_load], label=f"load {load:.0%}"
        )
    ax_torque.set_xlabel("Speed [rpm]")
    ax_torque.set_ylabel("Average torque [N.m]")
    ax_torque.legend()
    ax_torque.grid(True)
    ax_torque
    return


@app.cell
def _(mo):
    mo.md(r"""
    ## Currents and voltages at full load

    Below the base speed the current is at its limit and the voltage rises with the speed; above it the voltage is
    at its limit and a negative Id weakens the flux of the magnets.
    """)
    return


@app.cell
def _(Irms_max, Urms_max, plt, values):
    fig_dq, (ax_I, ax_U) = plt.subplots(1, 2, figsize=(11, 4))
    N0_full = values["N0"][-1]
    for name in ("Id", "Iq", "I0"):
        ax_I.plot(N0_full, values[name][-1], label=name)
    ax_I.axhline(Irms_max, color="k", linestyle="--", label="Irms_max")
    ax_I.set_xlabel("Speed [rpm]")
    ax_I.set_ylabel("Current [Arms]")
    ax_I.legend()
    ax_I.grid(True)
    for name in ("Ud", "Uq", "U0"):
        ax_U.plot(N0_full, values[name][-1], label=name)
    ax_U.axhline(Urms_max, color="k", linestyle="--", label="Urms_max")
    ax_U.set_xlabel("Speed [rpm]")
    ax_U.set_ylabel("Voltage [Vrms]")
    ax_U.legend()
    ax_U.grid(True)
    fig_dq
    return


@app.cell
def _(mo, values):
    Tem_full = values["Tem_av"][-1]
    mo.md(
        f"""
    ## Comparison with v1

    At full load, at the fidelity "full", pyleecan v1 gave a maximum torque of 342 N.m and 164 N.m at 8000 rpm
    (`tests/validation/test_elec_lut_dq_solve_mtpa.py`). Here: **{Tem_full.max():.0f} N.m** and
    **{Tem_full[-1]:.0f} N.m** at {values["N0"][-1, -1]:.0f} rpm.
    """
    )
    return


if __name__ == "__main__":
    app.run()
