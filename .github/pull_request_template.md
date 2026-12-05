## What and why

<!-- The change, and the issue it fixes or the need it answers (Fixes #123). -->

## Checklist

- [ ] A test for the fix or the feature (`tests/src_pyleecan/<package>/`, the smallest case showing it)
- [ ] An entry in `CHANGELOG.md` when a user sees the change
- [ ] Public API changed: recorded (`python tools/api/public_api.py`), a removal or rename deprecated first
      (`docs/developer/api_policy.md`)
- [ ] `uv run ruff check`, `uv run ruff format`, `uv run ty check` without error; the CI green
