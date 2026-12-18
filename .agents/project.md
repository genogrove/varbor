# Project profile

Read by the `github-workflow` skills (`create-pr`, `review-pr`, `merge-pr`) at
step 0. Everything generic lives in the plugin; this file is the part that is
specific to varbor.

---

## Agent plugins

```
grimoire/github-workflow   # /create-pr, /review-pr, /merge-pr
```

No language plugin: varbor is Python, and what the review needs to know about
this project's Python is in **Language and idioms** below.

Optional reviewers `review-pr` will use if they are installed, and name as
missing if they are not: `codex` (second opinion from a different model family)
and `ponytail` (over-engineering pass). Installs are scoped `user`, `project` or
`local`, so one installed for another checkout is absent here.

## Repo

`genogrove/varbor`

## What this project is

A Python library that predicts the effect of variants and splicing events on
annotated transcripts, using a pygenogrove graph of transcripts and their shared
exons as the annotation.

## Language and idioms

Python 3.10 is the floor (`requires-python = ">=3.10"`); CI runs 3.10 through
3.13, so nothing newer than 3.10 syntax.

- Prefer the standard library. `pathlib` over `os.path`, `dataclasses` over
  hand-written `__init__`, `enum` over string constants.
- **Helper functions and attributes are named plainly.** No leading-underscore
  prefix to mark something "private".
- Exceptions over sentinel returns. Never a bare `except:`.
- No mutable default arguments.
- Type hints on public functions.
- **`pygenogrove` is pinned exactly**, never a range. It decides how the
  annotation graph is written and read and it changes behaviour between
  versions, so a new one is adopted only after it has been tested against this
  library. A PR that widens that pin is a finding.
- Tests exercise real code paths — the real graph, the real reader — not stubs
  standing in for them.

## Defect class

**Coordinates.** Positions are 0-based with *both ends inclusive*, exons are
held in genomic order, and everything is strand-sensitive: on the minus strand
the transcript's first exon is the last in genomic order. Off-by-one at an exon
or CDS boundary, and orientation mistakes that only show on one strand, are the
mistakes this codebase gets wrong most often. Hunt those hardest, and check any
new boundary arithmetic against both strands.

## Labels

In use: `feature`, `enhancement`, `bug`, `refactor`, `release`, `documentation`,
plus GitHub's defaults.

Not present — do not use without creating them first: `hotfix`, `chore`, `docs`
(this repo has `documentation`), `test`, `revert`.

## Branch naming

`<prefix>/<short-description>`, with **no trailing issue number**.

Examples from history: `refactor/gffreader-parse-gtf`, `fix/start-stop-codons`,
`feat/nmd`, `release/v0.2.1`.

## Verify before pushing

The full suite from a clean virtual environment, which also proves the
`pygenogrove` pin resolves:

```
python3 -m venv /tmp/vcheck && /tmp/vcheck/bin/pip install -e '.[test]'
/tmp/vcheck/bin/pytest tests/ -q
```

Passing looks like `67 passed`. Confirm the versions are the intended ones with
`pip list | grep -iE 'varbor|pygenogrove'` — an editable install silently picks
up the working tree, so a test run proves the checkout, not the release.

Use an interpreter that is actually 3.10 or newer; a system `python3` may be far
older and will fail the build with a misleading `setup.py not found`.

## CI

`.github/workflows/test.yml` runs `pytest tests/ -v` on ubuntu-latest across
Python 3.10, 3.11, 3.12 and 3.13. "Tests pass" means all four cells.

## What a change silently invalidates

**Serialized `.gg` annotation graphs.** A graph written by an older varbor lacks
fields a newer one expects, and it **loads with wrong values rather than
failing** — v0.2.0 graphs are missing the CDS-end fields added in v0.2.1. Any
change to what goes into the graph must say in the CHANGELOG that existing
graphs have to be rebuilt.

Downstream, that graph is a cached workflow artifact whose rule may be triggered
only by the annotation file, so a stale graph will not rebuild on its own.

## CHANGELOG

Keep a Changelog format. Entries cite **the PR alone**:

```
([#<pr>](https://github.com/genogrove/varbor/pull/<pr>))
```

Sections in use: `### Added`, `### Changed`, `### Fixed`, `### Refactored`,
`### Removed`.

## Releases

**On demand only** — varbor is released when ScanNeo2 needs a version, not on a
schedule and not per change. A long `## [Unreleased]` section is normal here, not
a backlog. Release PRs go on `release/vX.Y.Z` with the `release` label, promote
`## [Unreleased]` to a version heading, and skip the review report: green CI is
enough.

## Taboos

- **Do not name the junction-based reference implementation** this library's
  behaviour was checked against. In public text call it "a junction-based
  reference implementation".
- **No cluster or infrastructure specifics** in PRs, issues or the CHANGELOG —
  node names, partitions, local disk sizes, absolute paths under the project
  filesystem. Describe conditions generically.
- **No measurements from a particular dataset** in the CHANGELOG — no cohort
  names, sample counts or per-run figures. A direction or proportion is fine
  where it tells a user what to expect.
