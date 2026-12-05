# Migrating code from pyleecan v1 to v2

For people and for AI agents. The tool does the mechanical part; this guide is for
what it reports.

## Before upgrading

- With **v1**, save every `.pkl` file again as `.json`: pickle files do not load
  in v2.
- `.h5` files: `uvx --with h5py ... pyleecan-migrate files my_results/` writes the `.json`
  ones next to them (v1 `.json` and `.json.gz` files load as they are).
- Put the code under version control: the tool edits the files in place.
- To stay on v1: `pip install "pyleecan<2"`.

## Procedure

1. `pyleecan-migrate my_code/` shows what would change; `--diff` shows the text.
2. `pyleecan-migrate my_code/ --write --report todo.json` converts the files.
3. Work through the report, kind by kind (below).
4. Run the code and its tests; compare the numbers with v1.

Rules for an AI agent:

- Do not edit by hand what the tool converts; do not add aliases or wrappers
  restoring the v1 names.
- An error at a v1 import names the v2 import to use.
- Look a name up instead of guessing: `pyleecan-migrate --lookup
  pyleecan.Functions.load` (module, name or class; it also gives the methods whose
  arguments changed).
- Never invent a container: give the object that really holds the other one. If
  it is not at hand, add it as an argument of the function and give it from its
  callers.
- Keep the numbers: a conversion changes no result. A different number is an error to
  explain, not a value to update in a test.

## What the report contains

| Kind | What to do |
|---|---|
| `container` | give the container to the method (next section) |
| `maybe` | the tool does not know the type of the object: if it is a pyleecan object, same as `container`; else nothing |
| `compare` | use `==` |
| `parent` | there is no `obj.parent`: use the variable holding the container, or add an argument |
| `constructor` | keyword arguments only; `init_dict=`: see Other changes |
| `removed` | the name does not exist in v2, the message gives the reason |
| `method` | the function is a method of the class named |
| `import` | not in the migration map: often a name that no longer existed in v1, or a private module |
| `string` | a v1 module name in a string |
| `file` | a `.pkl` or `.h5` file: use `.json` (next line) |
| `as_dict` | `as_dict` and `from_dict` do not exist, see Other changes |
| `logger` | `from pyleecan._core.logger_context import get_logger`, `get_logger(obj)` |
| `notebook` | the cell does not parse (incomplete or not Python): convert it by hand |

## Containers instead of parents

In v1 an object knew what held it (`slot.parent`). In v2 it does not: a method
needing its container takes it.

```python
# v1
surface = machine.stator.slot.comp_surface()
# v2
surface = machine.stator.slot.comp_surface(lam=machine.stator)
```

| Object | Argument | What to give |
|---|---|---|
| slot, hole, ventilation, bore, notch, winding | `lam` | the lamination |
| conductor, end winding | `winding`, `lam` | the winding, the lamination |
| lamination, frame | `machine` | the machine |
| skew | `lam`, `machine` | the lamination, the machine |
| equivalent circuit | `machine` | the machine of the simulation |
| input (`gen_input`) | `simu`, `output` | the simulation, its output |
| `OutElec`, `OutMag`, `OutLoss` | `output` | the `Output` |
| loss model | `loss`, `output` | the loss model container, the output |

`simu.run()` needs nothing. Without `machine`, a lamination label has no index
(`Stator`, not `Stator-0`).

In your own functions, add the container and pass it on:

```python
# v1
def slot_ratio(slot):
    return slot.comp_surface() / slot.parent.comp_surfaces()["Slam"]


# v2
def slot_ratio(slot, lam):
    return slot.comp_surface(lam=lam) / lam.comp_surfaces()["Slam"]
```

In a test, the fixture must keep the container: return the lamination, not only its
slot.

## Other changes

- `None` is accepted by the optional fields only (`Machine.frame`, the magnets of a
  hole...): give a value, or leave the argument out to get the default. A file having
  None still loads.
- Code written for the drafts of v2: `needed(value, "name")` and the `needed_*()` methods
  (`lam.needed_slot()`) are removed, the types say which fields are always set: the tool writes
  `value` and `lam.slot` (`lam.needed_pole_pair_number()` is `lam.get_pole_pair_number()`).
- `Class(field=-1)`: leave the argument out (same default value).
- `Class(field="file.json")` for an object: `Class(field=load("file.json"))`.
- `obj.copy()` is `obj.model_copy(deep=True)` (the old name raises an error: the one of
  pydantic would be shallow); `obj.compare(other)` is `obj == other`.
- `Class(init_dict=...)`: `obj.model_copy(deep=True)` to copy, `Class.from_object(obj)` to
  change the class, `load(data)` for saved data; `Class(init_str=path)` is
  `load(path)`.
- Own classes: `from pyleecan.model import PyleecanModel, NDArray, Complex`.
- `MagFEMM.comp_flux_airgap(output, axes_dict)` is `solve_slice`; `solve_FEMM` and `solve_FEMM_parallel` are
  `solve_timesteps` (not converted by the tool: these methods are called by `Magnetics.run`).
- Library of pyleecan: `load_machine("Toyota_Prius")` (`from pyleecan import load_machine`) in place of
  `load(join(DATA_DIR, "Machine", "Toyota_Prius.json"))`. The files of the library are in subfolders by type
  (`machine/ipmsm`, `material/magnet`...): a path is `library_path("machine", "Toyota_Prius.json")`
  (converted by the tool), a folder is in lowercase (`join(DATA_DIR, "machine")`).
- **Validation.** A value is checked when it is set: `CheckTypeError`,
  `CheckMinError`, `CheckMaxError` (`pyleecan.errors`). An int given to a float field is
  stored as a float. An unknown attribute is refused: store extra data elsewhere.
- **Lists and dicts are copied** when they are assigned to a field: change
  `obj.field`, not the variable given.
- `obj.as_dict()` is `obj.model_dump()` to read the values, `obj.model_dump_json()` for a
  JSON text (`Class.model_validate_json(text)`); `Class.from_dict(data)` is `load(data)`.
- **Files.** Objects are saved in `.json` files only (arrays, NaN and complex exact);
  `save(type_compression=1)` does not exist.
- **FEMM.** The functions are methods of `femm_pyleecan`, one object per FEMM
  instance: `femm = femm_pyleecan()`, `femm.draw_FEMM(...)`, and the FEMM commands with
  `femm.handler.mi_...`. The gmsh and PyVista functions are static methods of
  `gmsh_pyleecan` and `pv_plotter_pyleecan`.
- **SciDataTool** is `pyleecan.scidatatool`; `Norm_ref` is `NormRef`.
- **GUI.** The pages take their container (`PHoleM51(..., lam=lam, machine=machine)`);
  the signatures of the widgets are not in the migration map.
- **Functions stored in files** (`ParamExplorer`, `DataKeeper`, `PostFunction`: lambda
  source or `.py` file) are code too: convert the `.py` files with the tool.

## Your own classes (CSV files)

v2 has no class generator. The tool converts a class written with a CSV file and a
folder of methods into one module: the fields, the methods.
A worked example, with `.h5` files and the scripts using the classes:
`tutorials/tuto_migration_v1.ipynb`.

```
pyleecan-migrate classes MySlot.csv --methods Methods/ --output my_package/
```

- Give all your CSV files together (or their folder): the imports between your classes
  are written. In a fork of pyleecan, give `ClassesRef` and `Methods`: the classes that
  you did not change are skipped.
- The code of the methods is converted as above, and the containers read with
  `self.parent` become arguments (`lam=None`, `machine=None`), given to the methods of
  the object that need them. They are reported: check them, and give them in your calls.
- A pyleecan class that you modified becomes a subclass with your changes only
  (`MySlotW11(SlotW11)`, `--prefix`). Create it instead of the pyleecan class in your
  code; pyleecan itself, and the files saved with v1, still create `SlotW11`. Change
  `"__class__": "SlotW11"` in these files to load your fields. A change meant for
  everyone: propose it in the pyleecan class.
- What is left is in the report (`--report todo.json`): `parent` (containers to check),
  `maybe` (a call that may need a container), `type`, `value`, `method`, `import`,
  `changed` (method or field not as in v1: your change, or another version of pyleecan).
- Run `ruff check --fix` and `ruff format` on the result, then your tests.
- The code using these classes: give them to its conversion, it imports them from your
  package (`from pyleecan.Classes.MySlot import MySlot` becomes `from my_package.my_slot
  import MySlot`):
  `pyleecan-migrate my_code/ --classes MySlot.csv --methods Methods/ --package my_package`.
- Files saved with v1 holding your classes (`.h5` converted to `.json`) load once your package
  is imported (`import my_package`): its classes are then known by their name.

The result is a normal class, edited by hand:

```python
from typing import ClassVar

from pydantic import Field

from pyleecan.slot import Slot


class SlotMine(Slot):
    """My slot

    Attributes
    ----------
    W0 : float, default 0.01, minimum 0
        Slot opening [m]
    """

    W0: float = Field(default=0.01, ge=0)
    """Slot opening [m]"""

    _package: ClassVar[str] = "Slot"

    def comp_surface(self, lam=None, Ndisc=200): ...
```

To load a file holding objects of your class, import the module of the class
first: the class is then known by its name.

| CSV column | pydantic |
|---|---|
| property name, type | annotation (`float`, `int`, `str`, `Slot`, `list[Hole]`) |
| default value | `Field(default=...)`, a mutable one `Field(default_factory=list)` |
| min, max | `Field(ge=..., le=...)` |
| unit | at the end of the description, in brackets: `Slot opening [m]` (read by the GUI) |
| description | docstring below the field (shown by the editors when hovering it), copied in the `Attributes` section of the class docstring: `W0 : float, default 0.01, minimum 0`, the description on the line below (read at run time, also without the source) |
| mother class | base class |
| methods | methods in the class (first parameter `self`, containers as arguments) |
| constants | `NAME: ClassVar = value` |
