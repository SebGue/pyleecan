# API policy

What a version of pyleecan promises to the code and the files of its users, from 2.0.0.

## Versions

Pyleecan follows [semantic versioning](https://semver.org) on its public API: `MAJOR.MINOR.PATCH` (PEP 440 for the
pre-releases: `2.1.0rc1`).

- A **patch** version (`2.0.1`) fixes bugs; it changes no name.
- A **minor** version (`2.1.0`) adds names, and deprecates the ones to remove: they still work and warn.
- A **major** version (`3.0.0`) removes the deprecated names and makes the other incompatible changes.

## Python versions

A Python version is supported until its end of life (3.11: October 2027), not only the three years of
[SPEC 0](https://scientific-python.org/specs/spec-0000/): industrial computers upgrade late. It is dropped in a minor
version (`requires-python`, the classifiers, the CI and tox), announced in the CHANGELOG one version before; the
minimum versions of the dependencies follow (job `lowest` of the CI). A new Python version is added to the CI once
the dependencies give it wheels.

## Public API

Public:

- the names of the `__all__` of `pyleecan` (`load`, `load_machine`...), `pyleecan.definitions`, `pyleecan.model` and
  of the packages of classes (`pyleecan.slot`, `pyleecan.machine`, `pyleecan.simulation`...), imported from the
  package: `from pyleecan.slot import SlotW11`;
- the errors of `pyleecan.errors`;
- for these classes, their fields (names, types, units) and their public methods (names, parameters, keyword
  names);
- the files: a file saved by a version loads in the later versions (v1 files included, converted when they are
  loaded).

Not public, changed without notice: the names starting with `_`, the modules of the classes
(`pyleecan.slot.slot_w11`: import from the package), `pyleecan._core`, `pyleecan._vendor`, the interfaces with the
other tools (`pyleecan.interfaces`), the GUI (an application, not a library) and the command line tools of the
repository (`tools/`).

The numerical results are not frozen: a fix or an improvement of a model may change them in a minor version; the
CHANGELOG says so. A default value may change in a minor version for the same reason, said in the CHANGELOG too.

The public API is recorded in `tests/data/public_api.txt` (names, fields with their types, methods with their
parameters), and `tests/conventions/test_public_api.py` checks that the code still gives it: a change of the API is
made on purpose. After a change, record it again:

```
python tools/api/public_api.py
```

and say it in the CHANGELOG, under *Added*, *Changed*, *Deprecated* or *Removed*.

## Deprecation

A name to remove or rename is deprecated first, in a minor version: it keeps working and raises a
`DeprecationWarning` (shown by Python in scripts, notebooks and tests) saying what to use. It is removed in the next
major version at the earliest, after at least one minor version deprecated.

```python
from pyleecan._core.deprecation import deprecated, warn_deprecated


class Slot:
    def comp_height(self, *, lam):
        """Height of the slot [m]."""
        return 0.01

    @deprecated("2.1", use="Slot.comp_height", removed_in="3.0")
    def get_height(self, *, lam):
        """Height of the slot [m] (deprecated: ``comp_height``)."""
        return self.comp_height(lam=lam)


def comp_mass(lam=None, lamination=None):
    """A renamed argument: the old one works and warns."""
    if lamination is not None:
        warn_deprecated("argument lamination of comp_mass", "2.1", use="lam", removed_in="3.0")
        lam = lamination
    return lam
```

A field renamed in a class: the old name of the files is converted when they are loaded
(`pyleecan/_core/io/retrocompatibility.py`), so that the files keep loading after the removal.
