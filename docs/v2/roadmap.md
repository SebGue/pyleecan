# Pyleecan v2: roadmap

Overview of the change from the legacy, CSV-generated classes to pyleecan v2,
and text of the v2 pull request. Last update: 2026-11-29.

| File | Content |
|---|---|
| [phase1_benchmark.md](phase1_benchmark.md) | Phase 1: two candidate class backends built, validated against legacy and compared |
| [phase2_release.md](phase2_release.md) | Phase 2: the v2 release with the chosen backend (pydantic), steps and status |
| [backlog.md](backlog.md) | detailed tasks, findings and open decisions |
| [CHANGELOG.md](../../CHANGELOG.md) | what changes, in release-note form |

## Why

The legacy classes are generated from CSV files into hand-rolled Python
classes, with their own setters, type checks, serialization and parent links:

- a class cannot be read, changed or type-checked in one place: its fields are
  in a CSV file, its methods in one file each, its module is generated;
- the validation, copy, comparison and serialization code is ours to maintain,
  for 281 classes;
- parent links (`slot.parent`) hide the inputs of the methods, create reference
  cycles and break silently when an object is copied or shared;
- the layout (CamelCase packages, generator and data mixed with the code,
  several configuration files) does not follow the Python standards.

## Objectives

1. Classes built on a standard library, readable and type-checked, which are
   the single source (no CSV file, no generator).
2. Same results as legacy; machine files saved with v1 still load.
3. Explicit inputs: the methods receive their containers as arguments.
4. Standard repository layout, names, packaging, tests and type hints; Python
   3.11 to 3.14.
5. Git history kept: the author and date of the v1 lines stay visible.

## From legacy to v2

| | Legacy (v1) | Phase 1 | v2 |
|---|---|---|---|
| Class definition | CSV files | CSV files, two generated backends | the class modules |
| Class library | hand-rolled | dataclass + dacite, pydantic | pydantic |
| Methods | one file per method | `Methods_new`, inlined by the generator | in the class modules |
| Container access | parent links | argument, with a parent fallback | argument |
| SciDataTool | separate library | pyleecan sub-package | pyleecan sub-package |
| Import | `from pyleecan.Classes.SlotW11 import SlotW11` | `from pyleecan.Classes_pydantic.slot import SlotW11` | `from pyleecan.slot import SlotW11` |
| FEMM / GMSH / PyVista functions | modules of `Functions` | one interface object each | `pyleecan.interfaces` |

## Main decisions and why

| Decision | Why |
|---|---|
| pydantic as the class library | validation, serialization, error locations and schema are library features; its cost was mostly our legacy layer (benchmark below) |
| Two backends built in Phase 1 | the choice is based on measures on the same code, not on opinion |
| Generator first, then freeze | everything that can be automated is done once and tested; the rest by hand |
| No parent links | reference cycles, hidden inputs, silent loss of context |
| Containers given as arguments (`slot.comp_height(lam=lam)`) | the inputs of a method are visible and can be type-checked |
| Methods inlined in their class | one place to read a class, static typing, navigation |
| Class sub-packages at the root of `pyleecan` | short imports, one sub-package per physics |
| No fallback of the v1 imports | it would be incomplete (the method signatures change too) and heavy; a map, a conversion tool and a guide for AI agents convert the user code instead |
| v1 `.json` files still load | the designs of the users must not be lost |
| One file format: `.json` (orjson, large arrays in base64) | one format to maintain, readable, exact values; no `.h5` nor pickle |
| Lazy sub-package imports | `from pyleecan.slot import SlotW11` without import cycles or slow imports |
| `_core/`, `interfaces/`, `utils/` | class machinery, external tools and shared functions separated |
| Data inside the package, read-only | available after `pip install`; the files of the users are never overwritten |
| Absolute imports | readable, stable when a file moves |
| Legacy bugs fixed, not kept for parity | each one is listed under "Bug fixes" in the CHANGELOG |
| Octopus merge at the switch | keeps the git history although many files become one |

## Phase 1: comparison of the two backends (done)

One generator built both backends from the legacy sources: `Classes_new`
(dataclass + dacite) and `Classes_pydantic`. Both give the same results as
legacy on the migrated tests; the 37 machine files load and save with each.
Steps and report: [phase1_benchmark.md](phase1_benchmark.md) and the
[Step 18 report](backlog.md#step-18-report-2026-11-28-recommendation-accepted).

Time as a ratio to legacy (legacy = 1). The dataclass and first pydantic
columns are the Step 18 comparison, with the parent links; the last column is
pydantic without parent links and with the fast paths of Phase 2.

| Scenario | dataclass | pydantic, Step 18 | pydantic, Phase 2 | Accepted |
|---|---:|---:|---:|---:|
| `Segment()` | 1.9 | 8.6 | 2.6 | |
| `LamSlotWind()` | 1.7 | 5.0 | 0.5 | |
| `build_geometry` (Toyota Prius) | 1.8 | 8.3 | 2.2 | 3 |
| load 37 machine files | 1.6 | 2.6 | 1.0 | 2 |
| electrical simulation (EEC) | 1.2 | 2.5 | 1.06 | 1.5 |
| electrical simulation (EEC, PWM) | 1.0 | 1.8 | 1.24 | 1.5 |
| GUI, 11 setup pages | 1.0 | 1.4 | 0.9 | |

**Conclusion (2026-11-28): pydantic is kept.** The dataclass backend was the
fastest with the parent links, but two thirds of the pydantic cost was our
legacy layer. Without the links pydantic meets every accepted figure, and it
leaves less code to maintain than the hand-written dataclass validation and
loading.

## Phase 2: the v2 release (in progress)

Branch `release_v2`. Steps and status: [phase2_release.md](phase2_release.md).

| Step | Status |
|---|---|
| Parent links removed from the pydantic classes | done |
| Benchmark acceptance | done |
| Import form, module names, git history procedure | done |
| Dataclass backend deleted | done |
| Absolute imports | done |
| Python 3.11 to 3.14 | done (Windows) |
| Switch to the final layout, legacy deleted | done (2026-11-30) |
| Legacy compatibility layer removed | done |
| Type hints, GUI validation (from Phase 1) | done |
| Tests refactored, one configuration file | done; non-regression apart from validation: before the release |
| Data, packaging, executables | done, except the executables |
| Performance | done |
| FEMM 5.0, look-up tables (`LUTdqGrid`): before the release | in progress |
| Documentation, tutorials, migration tool | to do |
| Use cases (validation and non-regression on the same definitions) | to do |
| Mechanical model (`structural` -> `mechanical`: modal, vibration, noise) | to decide: before or after the release |

## What changes for the users

- **Imports:** `from pyleecan.slot import SlotW11`. The v1 imports are removed:
  the error names the new import. `pip install "pyleecan<2"` stays on v1 (branch
  `legacy`).
- **Containers:** a method needing its lamination, machine or output receives
  it as an argument. Without its machine, a lamination label has no index
  (`Stator` instead of `Stator-0`).
- **Validation:** done by the class on creation and assignment; an integer
  given to a `float` field is stored as a float.
- **Files:** v1 `.json` files load; a saved file may write `1.0` where v1 wrote
  `1`. `.pkl` files do not load: **save them as `.json` or `.h5` with v1 before
  upgrading**; `.h5` files are converted by `tools/migration`.
- **Own classes, functions and tests:** converted with `tools/migration` and the
  migration guide, written for AI agents as well as people.
- **Data:** the library is read from the package, the user folder holds the
  files of the user only.

## Merging the pull request

- **Merge commit only: never squash nor rebase.** The history of the v1 lines
  goes through an octopus merge; squashing would attribute them all to one
  commit.
- The rename-only commits of the switch do not import; `git bisect
  --first-parent` skips them.
- Read the history with **Blame** (`.git-blame-ignore-revs` is used by GitHub;
  locally `git config blame.ignoreRevsFile .git-blame-ignore-revs`). Prototype:
  60 % of the class lines on v1 commits, 38 % on the migration commits, checked
  on GitHub. The **History** page of a file does not go through the merge.
- The last commit with the legacy code is tagged.
