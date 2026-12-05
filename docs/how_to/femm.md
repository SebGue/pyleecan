# FEMM settings

The magnetic model `MagFEMM` draws the machine in [FEMM](https://www.femm.info) and solves it at each time step.

## Install

Pyleecan talks to FEMM with the commands of pyfemm: install it with the extra `femm` (`pip install pyleecan[femm]`,
or `[all]`), for both versions.

- **FEMM 5.0** (Windows, Linux, macOS): its installer sets `FEMM_DIR`; pyleecan also looks in `c:/femm-qt/bin`
  (Windows) and on the `PATH`. On Linux it can be built from its sources with
  `tools/femm/build_femm5_linux.sh` of the repository.
- **FEMM 4.2** (Windows only), through its COM interface.

When both are installed FEMM 5.0 is used. To choose: the environment variable `PYLEECAN_FEMM` (`4.2` or `5.0`),
or `config_dict["MAIN"]["FEMM_VERSION"]` (`from pyleecan.definitions import config_dict`).

## Speed

| Setting | Effect |
|---|---|
| `is_periodicity_a=True` | draws one period of the machine only |
| `is_periodicity_t=True` | solves one period of time only |
| `nb_worker=4` | solves the time steps in 4 FEMM instances in parallel |
| `Kmesh_fineness=0.5` | coarser mesh (`> 1`: finer) |
| `is_fast_draw=True` (default) | uses the symmetries of the laminations to draw faster |
| `is_set_previous=True` (default) | starts each step from the solution of the previous one |

The periodicities do not change the results: they are rebuilt on the whole machine.

## Materials

`type_BH_stator` and `type_BH_rotor`: `0` the B(H) curve of the material (default), `1` a linear one (its
`mur_lin`), `2` an infinite permeability.

## See what FEMM does

```python
from pyleecan.magnetics import MagFEMM

mag = MagFEMM(
    is_show_window=True,  # FEMM with its window: the drawing and the solving can be followed
    is_close_femm=False,  # FEMM left open at the end
    file_name="my_model",  # Name of the FEMM model file
)
```

`is_get_meshsolution=True` keeps the mesh and the fields of FEMM in the output
(`output.mag.meshsolution`), to plot them or to compute the losses.
