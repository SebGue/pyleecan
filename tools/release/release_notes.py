"""Release notes of a tag: its section of the CHANGELOG, after checking the version (release workflow).

``python tools/release/release_notes.py v2.0.0`` prints the section ``## [2.0.0]`` of ``CHANGELOG.md``; it fails
when the tag is not ``v`` + the version of ``pyproject.toml``, or when a final release has no date in its section
(``## [2.0.0] - 2027-01-15``, not ``Unreleased``). A pre-release (``v2.0.0a1``) takes the section of its release
(``2.0.0``), dated or not.
"""

import re
import sys
import tomllib
from pathlib import Path

from packaging.version import Version

ROOT = Path(__file__).resolve().parents[2]
"""Root of the repository"""
MAX_LENGTH = 125_000
"""Maximum length of the body of a GitHub release [characters]"""


def check_tag(tag: str, project_version: str) -> Version:
    """Version of a tag, checked against the version of the project.

    Parameters
    ----------
    tag : str
        Name of the tag (``v2.0.0``)
    project_version : str
        Version of ``pyproject.toml``

    Returns
    -------
    version : Version
        Version of the tag

    Raises
    ------
    ValueError
        The tag is not ``v`` + the version of the project
    """
    if not tag.startswith("v") or Version(tag[1:]) != Version(project_version):
        raise ValueError(
            f"Tag {tag!r}: expected 'v{project_version}' (version of pyproject.toml)"
        )
    return Version(tag[1:])


def changelog_section(changelog: str, version: Version) -> str:
    """Section of a version in the CHANGELOG, without its title.

    Parameters
    ----------
    changelog : str
        Text of ``CHANGELOG.md``
    version : Version
        Version released; a pre-release takes the section of its release

    Returns
    -------
    notes : str
        Text of the section

    Raises
    ------
    ValueError
        No section for the version, a final release without its date, or a section too long
    """
    release = version.base_version
    titles = list(
        re.finditer(
            r"^## \[(?P<version>[^\]]+)\](?P<rest>.*)$", changelog, re.MULTILINE
        )
    )
    for index, title in enumerate(titles):
        if title["version"] != release:
            continue
        if not version.is_prerelease and not re.search(
            r"\d{4}-\d{2}-\d{2}", title["rest"]
        ):
            raise ValueError(
                f"CHANGELOG: the section [{release}] has no date ({title['rest'].strip()!r})"
            )
        end = titles[index + 1].start() if index + 1 < len(titles) else len(changelog)
        notes = changelog[title.end() : end].strip() + "\n"
        if len(notes) > MAX_LENGTH:
            raise ValueError(
                f"CHANGELOG: the section [{release}] is too long for a GitHub release"
                f" ({len(notes)} > {MAX_LENGTH} characters)"
            )
        return notes
    raise ValueError(f"CHANGELOG: no section [{release}]")


def main(argv: list[str]) -> int:
    """Print the release notes of the tag given.

    Parameters
    ----------
    argv : list[str]
        Arguments: the name of the tag

    Returns
    -------
    status : int
        0 if the notes are printed, 1 otherwise
    """
    if len(argv) != 1:
        print("Usage: release_notes.py <tag>", file=sys.stderr)
        return 1
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    try:
        version = check_tag(argv[0], project["project"]["version"])
        notes = changelog_section(
            (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), version
        )
    except ValueError as error:
        print(error, file=sys.stderr)
        return 1
    sys.stdout.write(notes)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
