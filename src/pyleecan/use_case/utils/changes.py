"""Changes applied to an object: keyword arguments by field, nested for the objects it holds.

``{"Nt_tot": 4, "mag": {"Kmesh_fineness": 0.5}}`` sets ``Nt_tot`` and changes the field ``Kmesh_fineness`` of the
object in ``mag``; ``{"mag": MagElmer()}`` replaces the object. The fidelities of a use case and the variants of
its comparisons are changes.
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any

from pyleecan._core.pyleecan_model import PyleecanModel

SETTER = (
    "lambda simu, val: __import__('pyleecan.use_case.utils.changes',"
    " fromlist=['apply_changes']).apply_changes(simu, val)"
)
"""Setter of the comparison axes (a ParamExplorer setter saved by its source): applies a list of changes to the
simulation"""


def apply_changes(obj: PyleecanModel, changes: dict[str, Any] | list) -> None:
    """Apply changes to an object, in place.

    Parameters
    ----------
    obj : PyleecanModel
        Object changed
    changes : dict or list
        Values by field name: a dict for a field holding an object changes the fields of that object, any other
        value replaces the value of the field (an object given is copied); a list of such dicts is applied in
        order

    Raises
    ------
    AttributeError
        A name which is not a field of the object, or a change of the fields of a field holding no object
    """
    if isinstance(changes, list):
        for change in changes:
            apply_changes(obj, change)
        return
    fields = type(obj).model_fields
    for name, value in changes.items():
        if name not in fields:
            raise AttributeError(f"{type(obj).__name__} has no field {name}")
        current = getattr(obj, name)
        if isinstance(value, dict) and isinstance(current, PyleecanModel):
            apply_changes(current, value)
        elif isinstance(value, dict) and current is None:
            raise AttributeError(
                f"{type(obj).__name__}.{name} is None: give an object to change its fields"
            )
        else:
            setattr(obj, name, deepcopy(value))
