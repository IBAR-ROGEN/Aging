# CI branch-trigger proposal (`overnight/2026-12-17`)

**Status:** Could not run GitHub Actions for this branch from the overnight session.

## Why CI did not run

1. `.github/workflows/ci.yml` triggers are only:

```yaml
on:
  push:
    branches: [main, master]
  pull_request:
```

There is **no** `workflow_dispatch`, and push to `overnight/2026-12-17` is not in the push branch list.

2. `gh auth status` in this environment: **not logged into any GitHub hosts** (`gh auth login` required). Even if auth were present, without `workflow_dispatch` or a PR / main push, `gh workflow run` / branch listing would not start this workflow as written.

Per overnight R1: do **not** open a PR; do **not** edit the workflow in this session solely to force a run. This file is the proposal only.

## Smallest workflow diff (proposal only — not applied)

Add `workflow_dispatch` so a human can start CI on the overnight branch without a PR:

```diff
 on:
   push:
     branches: [main, master]
   pull_request:
+  workflow_dispatch:
```

Optional tighter alternative (still proposal): also allow push to the overnight branch name — larger surface than `workflow_dispatch` alone; prefer dispatch.

## Exact command (after the diff is merged to the default branch, or if dispatch is already present)

```bash
gh auth login   # if needed
gh workflow run ci.yml --ref overnight/2026-12-17
gh run list --workflow=ci.yml --branch overnight/2026-12-17 --limit 5
```

To inspect jobs/URLs once a run exists:

```bash
gh run view <run-id> --json url,status,conclusion,jobs
```

## Runner / Python / pysam (from CI file + lock metadata only; no installs)

| Item | Source | Value |
|------|--------|-------|
| Runner OS | `.github/workflows/ci.yml` `runs-on` | `ubuntu-latest` (all jobs inspected) |
| Dependency install | `ci.yml` | `uv sync --frozen --extra dev` |
| Python constraint | `pyproject.toml` `requires-python` | `>=3.12` |
| mypy / tool pin | `pyproject.toml` `python_version` | `3.12` |
| pysam declared | `pyproject.toml` | main `pysam>=0.24.1`; optional seq `pysam>=0.22` |
| pysam locked | `uv.lock` | version **0.24.1** |
| CI-relevant wheel present in lock | `uv.lock` wheels for pysam 0.24.1 | **yes:** `cp312-cp312-manylinux_2_24_x86_64.manylinux_2_28_x86_64` (also macos x86_64/arm64, manylinux aarch64, musllinux, cp313+) |

No package install was performed for this check.
