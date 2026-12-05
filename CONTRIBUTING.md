# Contributing to pyleecan

Thanks for helping. Pyleecan is maintained by a small team: short, tested changes are merged the fastest.

## Report a bug, ask for a feature

Open an issue with its form: for a bug, a short script or file which reproduces it, the traceback and the versions.
A security vulnerability is reported privately ([SECURITY.md](SECURITY.md)).

## Propose a change

1. Set up the environment ([developer guide: setup](docs/developer/setup.md)):

   ```
   git clone https://github.com/Eomys/pyleecan
   cd pyleecan
   uv sync --all-extras
   ```

2. Make the change on a branch of your fork, with a test (the smallest case showing the fix or the feature, in the
   folder of its package: `tests/src_pyleecan/<package>/`; [the tests](docs/developer/tests.md)).
3. Check it as the CI does:

   ```
   uv run pytest -m "not slow and not very_slow and not femm and not elmer"
   uv run ruff check
   uv run ruff format
   uv run ty check
   ```

   `uvx pre-commit install` runs ruff and the checks of the files before each commit.

4. Add an entry to [CHANGELOG.md](CHANGELOG.md) when a user sees the change. A change of the public API (a name, a
   field, a parameter) is recorded (`python tools/api/public_api.py`) and follows the
   [API policy](docs/developer/api_policy.md): a removal or a rename is deprecated first.
5. Open a pull request on the branch `master`; its template lists these points.

The conventions of the code (layout of a class module, docstrings, imports, names) are in the
[developer guide](docs/developer/index.md) and checked by `tests/conventions`; a new class follows
[writing a class](docs/developer/new_class.md).

## With an AI agent

[CLAUDE.md](CLAUDE.md) describes the code base and its conventions for an agent (Claude Code, or any agent reading
it). The changes it makes follow the same rules: tests, CHANGELOG, review by a person before the pull request.

## Code of conduct

Everyone taking part follows the [code of conduct](CODE_OF_CONDUCT.md).
