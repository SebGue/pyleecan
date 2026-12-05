"""Release notes of a tag (tools/release/release_notes.py)."""

import sys

import pytest
from packaging.version import Version

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "tools" / "release"))

from release_notes import changelog_section, check_tag, main  # noqa: E402

CHANGELOG = """# Changelog

## [2.1.0] - Unreleased

- New thing.

## [2.0.0] - 2027-01-15

- Version 2.

## [1.5.2] - 2023-05-01

- Old.
"""
"""CHANGELOG of the tests"""


def test_check_tag():
    assert check_tag("v2.0.0a1", "2.0.0a1") == Version("2.0.0a1")
    for tag in ("2.0.0a1", "v2.0.0", "v2.0.0a2"):
        with pytest.raises(ValueError, match="expected 'v2.0.0a1'"):
            check_tag(tag, "2.0.0a1")


def test_section():
    assert changelog_section(CHANGELOG, Version("2.0.0")) == "- Version 2.\n"
    assert changelog_section(CHANGELOG, Version("1.5.2")) == "- Old.\n"
    # A pre-release takes the section of its release, dated or not
    assert changelog_section(CHANGELOG, Version("2.1.0rc1")) == "- New thing.\n"


def test_section_refused():
    with pytest.raises(ValueError, match=r"the section \[2.1.0\] has no date"):
        changelog_section(CHANGELOG, Version("2.1.0"))
    with pytest.raises(ValueError, match=r"no section \[3.0.0\]"):
        changelog_section(CHANGELOG, Version("3.0.0"))
    long = CHANGELOG.replace("- Old.", "- Old." * 30_000)
    with pytest.raises(ValueError, match="too long for a GitHub release"):
        changelog_section(long, Version("1.5.2"))


def test_main(capsys):
    """The tag of the version of the repository gives its notes."""
    from pyleecan import __version__

    assert main([f"v{__version__}"]) == 0
    assert capsys.readouterr().out.startswith("Differences between pyleecan v1")
    assert main(["v0.0.1"]) == 1
    assert "expected" in capsys.readouterr().err
