# Release

A tag `v<version>` publishes a release: the workflow `.github/workflows/release.yml` checks it, publishes the
package on PyPI, then makes the GitHub release, which Zenodo archives.

## Steps

1. The version in `pyproject.toml` (`version = "2.1.0"`, PEP 440; `2.1.0rc1` for a pre-release), then `uv lock`;
   the same version in `CITATION.cff` (tested), with `date-released` for a release.
2. The section of the version in `CHANGELOG.md` dated: `## [2.1.0] - 2027-03-01` (a pre-release may keep
   `Unreleased`; it takes the section of its release).
3. The public API recorded again if it changed (see [API policy](api_policy.md)), the CI green on the commit.
4. The tag, pushed:

   ```
   git tag v2.1.0
   git push origin v2.1.0
   ```

The workflow:

- `build`: the tag is `v` + the version of `pyproject.toml` and the CHANGELOG has its section, dated for a release
  (`tools/release/release_notes.py`, which writes the notes); the fast tests; `uv build`; the wheel installed alone in
  a clean environment, without the extras, and checked (`tools/release/check_wheel.py`: version, public names, a
  machine of the library);
- `pypi`: publication by Trusted Publishing (no token stored);
- `github`: the GitHub release with the wheel, the sdist and the section of the CHANGELOG (marked pre-release for the
  `a`, `b` and `rc` versions).

A step which fails stops the next ones: nothing is published by halves. A wrong tag is deleted
(`git push --delete origin v2.1.0`) and pushed again once fixed; a version published on PyPI can't be replaced, the
next one fixes it.

## Once, by a maintainer

- PyPI: in the settings of the project `pyleecan`, *Publishing*, a trusted publisher for GitHub: the repository,
  workflow `release.yml`, environment `pypi`.
- GitHub: in the settings of the repository, an environment `pypi` (reviewers who approve each publication, if
  wanted).
- Zenodo: the repository enabled in the GitHub settings of Zenodo; each GitHub release then gets a DOI, described
  by `CITATION.cff`.
