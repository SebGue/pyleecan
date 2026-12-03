# The package

Source in `src/pyleecan/`, tests in `tests/`, tutorials in `tutorials/`.

| Folder | Role |
|---|---|
| `machine/`, `slot/`, `geometry/`, `material/`, `simulation/`, `electrical/`, `magnetics/`, `force/`, `loss/`, `structural/`, `output/`, `post/`, `mesh/`, `optimization/`, `import_data/`, `scidatatool/` | the classes, one module per class (`slot/slot_w11.py`: `SlotW11`); the functions of a package in its `utils/` |
| `_core/` | base class (`PyleecanModel`), class lookup, errors, checks, equality; `_core/config/`: paths, configuration, loggers, plot styles; `_core/io/`: load, save, files of v1 |
| `interfaces/` | FEMM (4.2 and 5.0), gmsh, PyVista, Elmer, Motor-CAD |
| `gui/` | the graphical interface (PySide6) |
| `library/` | machines and materials, read only (`machine/<type>`, `material/<kind>`) |
| `_vendor/` | vendored libraries (smoot, swat_em), edited as little as possible |

## Classes

The classes are [pydantic](https://docs.pydantic.dev) models written by hand (no generator): their fields,
then their methods. `PyleecanModel` adds the checks of the values at assignment, `==` on every value, the deep
copies (`model_copy(deep=True)`), `save` and `load`. The classes of a package are imported on first use
(`from pyleecan.slot import SlotW11`), so importing pyleecan stays fast and has no import cycle.

## Principles

- **No parent links.** An object does not know its container: a method needing it takes it as a keyword-only
  argument (`slot.comp_height(lam=lam)`), required when the method always needs it, the same in a whole family
  of classes.
- **None only where it means something.** A field is typed `X | None` only when "no value" is valid. A method
  which needs a value of such a field checks it in its body, with an error saying what to do (run the
  electrical model, give the operating point...). Incomplete objects (files being loaded, drafts of the GUI) are allowed in `_core/incomplete.py` only.
- **Heavy libraries are loaded when used**: `from pyleecan._core.lazy_modules import plt` (and `pv`, `pd`...).
- **Absolute imports**, from the module of the class inside the package.
