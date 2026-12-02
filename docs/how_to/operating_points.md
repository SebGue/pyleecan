# Sweep operating points

A multi-simulation runs the same simulation at several operating points: here the torque of the Toyota
Prius motor against the angle of its current, at 2000 rpm and 177 Arms. It needs FEMM.

```python
import numpy as np

from pyleecan import load_machine
from pyleecan.magnetics import MagFEMM
from pyleecan.simulation import DataKeeper, InputCurrent, OPdq, Simu1, VarLoadCurrent

machine = load_machine("Toyota_Prius")
simu = Simu1(name="sweep", machine=machine)
simu.input = InputCurrent(OP=OPdq(N0=2000), Nt_tot=8, Na_tot=2048)
simu.mag = MagFEMM(is_periodicity_a=True, is_periodicity_t=True, nb_worker=4)
```

With the periodicities, 8 time steps leave one step to compute per operating point: enough for the average
torque. Give more (`Nt_tot=48`) for the torque ripple.

## The operating points

One line per operating point; the columns are named in `set_OP_array`:

```python
Phi0 = np.linspace(90, 180, 4) * np.pi / 180  # Current angle [rad]
OP_matrix = np.zeros((Phi0.size, 3))
OP_matrix[:, 0] = 2000  # Speed [rpm]
OP_matrix[:, 1] = 250 / np.sqrt(2)  # Current [Arms]
OP_matrix[:, 2] = Phi0

simu.var_simu = VarLoadCurrent()
simu.var_simu.set_OP_array(OP_matrix, "N0", "I0", "Phi0", simu=simu)
```

## What to keep

The average torque and the currents are kept for each point. A `DataKeeper` keeps another value, computed from
the output of each simulation:

```python
simu.var_simu.datakeeper_list = [
    DataKeeper(
        name="Current angle",
        symbol="Phi0",
        unit="rad",
        keeper="lambda output: output.elec.OP.get_I0_Phi0()['Phi0']",
    )
]
xoutput = simu.run()
print(xoutput["Tem_av"].result)  # One average torque per operating point [N.m]
xoutput.plot_multi("Phi0", "Tem_av")
```
