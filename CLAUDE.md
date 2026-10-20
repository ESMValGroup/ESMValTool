# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

Environments and tasks are managed with pixi (`[tool.pixi.*]` in `pyproject.toml`; the lock file is `pixi.lock`).

- Install/enter the default dev environment: `pixi shell` (or prefix commands with `pixi run --as-is`, as CI does)
- Run all tests: `pixi run test` (runs `pytest`; CI uses `pixi run --as-is test -n 4`)
- Run a single test file: `pytest tests/unit/test_lint.py`
- Run a single test: `pytest tests/unit/test_lint.py::test_nclcodestyle`
- Lint/format (ruff, codespell, trailing whitespace, etc.): `pre-commit run --all` (ruff version is pinned to 0.14.5 in both `.pre-commit-config.yaml` and `pyproject.toml`; keep them in sync)
- Build docs: `pixi run doc` (Sphinx, output in `doc/sphinx/build`)
- Other pixi environments (`esmvaltool-base`, `esmvaltool-ncl`, `esmvaltool-r`, `test-py312`, `test-py313`, `test-py314`, ...) are listed under `[tool.pixi.environments]`. Use `-e <env>` to select one.

Pytest config (`[tool.pytest.ini_options]`) already adds `--doctest-modules`, coverage and HTML reports, and ignores `archive/`. Expect `test-reports/` to be produced.

## Architecture

ESMValTool is a diagnostics package for climate model evaluation. The heavy lifting for data loading and preprocessing lives in the separate **ESMValCore** package (a dependency, pinned in `[tool.pixi.feature.esmvalcore]`); this repo holds the diagnostics, recipes, CMORizers, and tooling. The `esmvaltool` CLI itself comes from ESMValCore.

- **Recipes** (`esmvaltool/recipes/`) are YAML files that declare datasets, preprocessor steps, and which diagnostic script to run with which settings. A recipe is the usual entry point for understanding what a diagnostic does.
- **Diagnostic scripts** (`esmvaltool/diag_scripts/<name>/`) are standalone programs (Python, NCL, or R) that ESMValCore launches with a settings file. They receive preprocessed data through the `cfg` dictionary and the metadata/file lists it describes. Python diagnostics typically wrap their entry point with `run_diagnostic` from `esmvaltool/diag_scripts/shared/`.
- **Shared diagnostic helpers** (`esmvaltool/diag_scripts/shared/`) hold the common plumbing used across diagnostics. `_base.py` has `run_diagnostic`, `save_figure`/`save_data`, provenance logging and metadata selection/grouping helpers. `_diag.py` has the `Variables` and `Datasets` classes for Python diagnostics. Other modules include `io.py`, `iris_helpers.py`, `names.py`, `plot/`, and `_validation.py`. Companion `.ncl` and `external.R` files provide the same for NCL and R. Read these before writing a new diagnostic so you reuse rather than duplicate.
- **Diagnostic naming/layout** is governed by a convention test (`tests/unit/test_naming.py`), so new files and folders must follow it.
- **CMORizers** (`esmvaltool/cmorizers/`, dataset formatters under `esmvaltool/cmorizers/data/formatters/datasets/`, with recipes under `esmvaltool/recipes/cmorizers/`) convert raw observational and reanalysis datasets into CMOR-compliant NetCDF that recipes can then consume.
- **Config references** (`esmvaltool/config-references.yml`) hold the bibliographic references that diagnostics cite in their provenance output.
- **Utilities** (`esmvaltool/utils/`) contain developer tools, including the NCL code style checker (`utils/nclcodestyle`), release-note drafting, and the recipe test workflow.

### Tests

- `tests/unit/` covers utilities, lint checks (NCL style via `test_lint.py`), naming conventions, recipe validation (`test_recipes.py`), and some diagnostics and CMORizers.
- `tests/integration/` runs diagnostics end-to-end on synthetic data (`diagnostic.py`, `diagnostic.ncl`, `diagnostic.R`, `recipe_filler.yml`) and checks that recipes load. Image-producing tests carry the `diagnostic_image_output` marker and compare outputs with imagehash.
- `tests/sample_data/` holds the sample inputs used by the integration tests.
- Some tests skip when a required tool is missing (see `pytest.skip` in `tests/conftest.py`). The NCL and R paths need the `esmvaltool-ncl`/`esmvaltool-r` pixi environments.

### Repository hygiene

- `archive/` is excluded from pytest and pre-commit. Third-party subtrees such as `diag_scripts/cvdp/`, `diag_scripts/extreme_events/climdex.pcic.ncdf/` and `utils/nclcodestyle/` are excluded from pre-commit, so do not reformat them.
- `pixi.lock` is excluded from pre-commit; regenerate it through pixi rather than editing it by hand.
