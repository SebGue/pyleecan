# Writing a class

A new class is a module of its package, named after it in snake case (`SlotMine` in `slot/slot_mine.py`):

```python
from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic import Field

from pyleecan.slot.slot import Slot

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination


class SlotMine(Slot):
    """Rectangular slot

    Attributes
    ----------
    W0 : float
        Slot width
        Unit: m; Default: 0.01; Minimum: 0
    H0 : float
        Slot height
        Unit: m; Default: 0.02; Minimum: 0
    """

    W0: float = Field(default=0.01, ge=0, json_schema_extra={"unit": "m"})
    H0: float = Field(default=0.02, ge=0, json_schema_extra={"unit": "m"})

    def comp_surface(self, *, lam: Lamination) -> float:
        """Surface of the slot [m²]"""
        return self.W0 * self.H0
```

- **Layout**: the class first (its fields, then its methods in alphabetical order), then the functions of the
  module; before the class, only what its definition uses.
- **Fields**: a type and a default (`Field` for the limits and the unit). A field is described in the `Attributes`
  section of the class docstring, not by a docstring below it: the editors, the documentation and the GUI (help
  texts, also in an executable) read it there. Write the description by hand; the line of the type and the line
  of the unit, default and limits are written by `uv run python tools/docs/write_attributes.py`, which also adds
  a new field to the section, to be described (`tests/conventions/test_attributes_sections.py`).
- **Docstrings** in numpy style: one line is enough; a section, when there is one, is complete and matches the
  signature.
- **Registration**: add the class to the `__init__.py` of its package (the name of its module), so that
  `from pyleecan.slot import SlotMine` works and the files holding it load.
- **Tests**: `tests/src_pyleecan/slot/test_slot_mine.py`; `tests/src_pyleecan/core/test_every_class.py` creates,
  copies, saves and loads every class.

The rules are checked by the tests of `tests/conventions` (layout, docstrings, imports, containers): run them
before a commit.
