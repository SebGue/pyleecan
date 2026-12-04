"""Custom setters: methods called when a field is assigned.

A setter (``SlotW11._set_W3``, listed in ``_custom_setters``) can have a side effect, or
convert the value. It stores the value with ``self.W3 = value``: this inner assignment is
the normal validated one, the setter is not called again.
"""

from contextvars import ContextVar

_DEFERRED_SETTERS = ContextVar("_DEFERRED_SETTERS", default=frozenset())
"""Custom-setter fields of the object being built, set after its validation or left empty"""

_IN_CUSTOM_SETTER = set()
"""(id of the object, field name) of the custom setters being run"""


def in_custom_setter(obj, name):
    """True while the custom setter of this field runs (its inner assignment)."""
    return (id(obj), name) in _IN_CUSTOM_SETTER


def call_custom_setter(obj, name, value):
    """Assign a field through its custom setter method (_set_<name>)."""
    key = (id(obj), name)
    _IN_CUSTOM_SETTER.add(key)
    try:
        getattr(obj, "_set_" + name)(value)
    finally:
        _IN_CUSTOM_SETTER.discard(key)
