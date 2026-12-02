# Concepts

## Objects

Everything in pyleecan is an object of a class: a machine holds its laminations, a lamination its slot and its
winding, a simulation its machine and its models. The classes are grouped by package and imported from it:

```python
from pyleecan import load_machine
from pyleecan.slot import SlotW11

machine = load_machine("Toyota_Prius")  # A machine of the library
print(type(machine).__name__)  # MachineIPMSM
print(type(machine.stator.slot).__name__)  # SlotW11
print(machine.stator.slot.W0)  # Slot opening [m]
```

| Package | Content |
|---|---|
| `pyleecan.machine` | machines, laminations, windings, conductors, magnets, notches, bores |
| `pyleecan.slot` | slots, holes, ventilations |
| `pyleecan.geometry` | lines, arcs, surfaces |
| `pyleecan.material` | materials and their properties |
| `pyleecan.simulation` | simulations, inputs, operating points, multi-simulations |
| `pyleecan.electrical`, `magnetics`, `force`, `loss`, `structural` | models of each physics |
| `pyleecan.output` | results of a simulation |
| `pyleecan.post`, `optimization`, `mesh`, `scidatatool` | post-processing, optimization, meshes, data |

The functions of the package are in `pyleecan` itself: `load`, `load_machine`, `load_material`,
`library_path`.

## Checked values

A value is checked when it is set (type, limits), and an object is created with keyword arguments only:

```python
from pyleecan.errors import CheckMinError

try:
    machine.stator.slot.W0 = -1
except CheckMinError as error:
    print(error)  # W0 must be >= 0, -1 given

slot = SlotW11(Zs=48, W0=2e-3, H0=1e-3, H1=1e-3, W1=5e-3, H2=20e-3, W2=6e-3, R1=1e-3)
```

The errors are in `pyleecan.errors`. A geometry which is not possible (a slot wider than its tooth...) is found by
the `check` methods, called before a simulation.

## Containers

An object does not know what holds it: a method which needs its container takes it as a keyword argument.

```python
surface = machine.stator.slot.comp_surface(lam=machine.stator)  # The slot needs its lamination
print(surface)  # [m²]
```

| Object | Argument |
|---|---|
| slot, hole, ventilation, bore, notch, winding | `lam`: the lamination |
| conductor, end winding | `winding`, `lam` |
| lamination, frame | `machine` |
| equivalent circuit | `machine` |
| outputs (`OutElec`, `OutMag`...) | `output` |

## Copy, compare, save

```python
from pyleecan import load

other = machine.model_copy(deep=True)  # Independent copy
other.stator.slot.H2 *= 1.1
print(other == machine)  # False: == compares every value

machine.save("my_machine.json")
print(load("my_machine.json") == machine)  # True
```

The files are `.json` (arrays and complex numbers included, exact). `model_dump()` gives the values as a dict.
Files saved by pyleecan v1 in `.json` load as they are; see [the migration guide](../migration.md) for the
other ones and for code written for v1.

## Library

The library holds machines and materials, read only. `load_machine` and `load_material` take their name;
`library_path("machine", "Toyota_Prius")` gives the path of the file. Save your own objects in your folders.

```python
from pyleecan import load_material

steel = load_material("M400-50A")
print(steel.name)
```
