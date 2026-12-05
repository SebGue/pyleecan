# pyleecan

Python Library for Electrical Engineering Computational Analysis: a simulation framework for the multiphysic
design and optimization of electrical machines and drives (geometry, windings, magnetics with FEMM, electrical
equivalent circuits, forces, losses, mechanics (stresses), optimization, graphical interface).

Pyleecan is open source (Apache 2.0) and is meant for reproducible research in electrical engineering.

## Installation

```
pip install pyleecan[all]
```

or, in a project managed with [uv](https://docs.astral.sh/uv/): `uv add pyleecan --extra all`. `pip install pyleecan`
alone installs what computes and plots with matplotlib; the other parts are extras: `gui` (PySide6), `femm`
(pyfemm), `mesh` (PyVista, meshio, pyuff), `excel` (openpyxl, xlrd), `gif` (imageio), `motorcad` (sympy), `gmsh`,
`optimization` (deap, pymoo, smt), `omp` (scikit-learn). A missing one is named by the error
(`pip install pyleecan[femm]`). The magnetic simulations use [FEMM](https://www.femm.info) (FEMM 4.2 or 5.0 on
Windows, FEMM 5.0 on Linux).

## First steps

```python
from pyleecan import load_machine

machine = load_machine("Toyota_Prius")  # A machine of the library
machine.plot()
print(machine.stator.slot.comp_surface(lam=machine.stator))  # Surface of a slot [m²]
```

The classes are imported from their package (`from pyleecan.slot import SlotW11`), the functions of the
package from `pyleecan` (`load`, `load_machine`, `load_material`). Every object checks its values when they are
set, saves itself in a `.json` file (`machine.save("my_machine.json")`) and loads back with `load`.

```{toctree}
:maxdepth: 2

user_guide/index
how_to/index
developer/index
migration
api
changelog
```
