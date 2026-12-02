# A first simulation

A magnetic simulation of the Toyota Prius 2004 motor with FEMM, at one operating point. It needs
[FEMM](https://www.femm.info) (see [FEMM settings](../how_to/femm.md)).

## The simulation

A simulation (`Simu1`) holds the machine, the input (the operating point and the discretization) and the
models to run. Here the currents are given (`InputCurrent`) and only the magnetic model runs (`MagFEMM`):

```python
from pyleecan import load_machine
from pyleecan.magnetics import MagFEMM
from pyleecan.simulation import InputCurrent, OPdq, Simu1

machine = load_machine("Toyota_Prius")
simu = Simu1(name="first_simulation", machine=machine)
simu.input = InputCurrent(
    OP=OPdq(N0=1000, Id_ref=-100, Iq_ref=200),  # Speed [rpm], dq currents [Arms]
    Nt_tot=16,  # Time steps
    Na_tot=2048,  # Points along the air gap
)
simu.mag = MagFEMM(
    is_periodicity_a=True,  # One period of the machine only
    is_periodicity_t=True,  # One electrical period only
    nb_worker=4,  # FEMM instances in parallel
)
```

The periodicities and the workers only make the simulation faster: the results are those of the whole machine.

## Run and results

```python
output = simu.run()
print(output.mag.Tem_av)  # Average torque [N.m]
print(output.mag.Tem_rip_pp)  # Torque ripple, peak to peak [N.m]
```

The results are in `output`: `output.mag` for the magnetic model (air gap flux density `B`, torque `Tem`,
flux linkage `Phi_wind_stator`...), `output.elec` for the electrical one. They are data objects, which plot
themselves along any of their axes:

```python
output.mag.B.plot_2D_Data("angle{°}", "time[0]")  # Air gap flux density at the first time step
output.mag.Tem.plot_2D_Data("time")  # Torque over time
```

## Next

- [Sweep operating points](../how_to/operating_points.md).
- [Change a machine](../how_to/modify_machine.md).
- The classes and their fields: [API reference](../api.md).
