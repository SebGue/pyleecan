"""Deprecation of the public API (pyleecan._core.deprecation)."""

import pytest

from pyleecan._core.deprecation import deprecated, deprecation_message, warn_deprecated


def test_deprecated_function():
    """The old function works, warns, and the warning points to the caller."""

    @deprecated("2.1", use="new_function", removed_in="2.3")
    def old_function(a, b=1):
        """Old function."""
        return a + b

    with pytest.warns(DeprecationWarning) as record:
        assert old_function(1, b=2) == 3
    (warning,) = record
    assert str(warning.message) == (
        "test_deprecated_function.<locals>.old_function is deprecated since pyleecan 2.1 and will be "
        "removed in 2.3: use new_function"
    )
    assert warning.filename == __file__
    assert old_function.__doc__ == "Old function."


def test_deprecated_method():
    class Machine:
        @deprecated("2.1", use="Machine.comp_mass")
        def get_mass(self):
            return 2.0

    with pytest.warns(
        DeprecationWarning,
        match=r"Machine.get_mass is deprecated .*: use Machine.comp_mass",
    ):
        assert Machine().get_mass() == 2.0


def test_warn_deprecated():
    """An argument or a value deprecated, in the body of a function."""

    def function(lam=None, lamination=None):
        if lamination is not None:
            warn_deprecated("argument lamination", "2.1", use="lam")
            lam = lamination
        return lam

    with pytest.warns(DeprecationWarning) as record:
        assert function(lamination=3) == 3
    assert record[0].filename == __file__
    assert (
        deprecation_message("x", "2.1")
        == "x is deprecated since pyleecan 2.1 and will be removed in a later version"
    )
