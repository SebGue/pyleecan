"""Support shared by the Pyleecan class implementations.

The modules of this package do not depend on how the classes are implemented
(pydantic models):

- ``base``: ``PyleecanBase``, marker base of every Pyleecan class base
- ``class_lookup``: module name of a class and class lookup by name
- ``class_info``: class information rebuilt from the classes (``ClassInfo``)
- ``check``: legacy value checks
- ``femm_handler``: FEMM driver used by ``MagFEMM``
- ``errors``: generated, do not edit by hand
"""
