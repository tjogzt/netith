# A4 Tier 1 verification report

Date: 2026-12-24. Branch: `a1-identity-and-config-2026-12-24`. Formal export commit: `3db2bcab47309805c917a8d08d4cc7d7a7370738` (`A3 formal export: replace submission snapshot from canonical root`), parent `84af9fc` tagged `a3-accepted-2026-12-24`.

## 1. Formal overwrite

- Tag `a3-accepted-2026-12-24` was created on `84af9fc` before the overwrite.
- Fresh exporter output was generated at `results/a4_formal_export_20261224_152739/submission`, byte-identical to A3 dry-run (`diff -rq` exit 0), manifest rows 253 / bad 0.
- Old `submission/` moved to `.checkpoint/submission_pre_formal_20261224_152739`; export moved into `submission/`.
- Verification against pre-export `submission/`: **175 non-manifest changes**, **2 additions** (`docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`, `docs/SYNTHETIC_PROCEDURES.md`), **0 deletions**; `MANIFEST.md` additionally changed (total git status: 176 M incl. manifest + 2 A). Matches A3 dry-run. Committed separately as `3db2bca`.
- `submission/` working tree is clean after the commit; no analysis result files were overwritten.

## 2. Tier 1 commands and results

Environment: `PYTHONDONTWRITEBYTECODE=1`, `env -u PYTHONPATH` (the session had `PYTHONPATH` pointing at Hermes's Python 3.14 venv, which caused an initial pytest import failure; the rerun used clean environment). pytest used `-p no:cacheprovider`. Logs and exit codes are in `results/a4_tier1_20261224_152759/`.

| Check | Command (cwd root unless noted) | Result |
|---|---|---|
| pytest (canonical root) | `env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 /opt/anaconda3/bin/python3 -m pytest tests/ -q -p no:cacheprovider` | **32 passed, 12 warnings**, exit 0 (1.98s) |
| pytest (formal submission copy) | same command in `submission/` | **32 passed, 12 warnings**, exit 0 (0.78s) |
| consistency | `env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 /opt/anaconda3/bin/python3 scripts/08_tests/verify_consistency.py` | **32 checks, 0 problems; ALL CONSISTENCY CHECKS PASSED**, exit 0 |
| path resolver | forced `NETITH_DATA_ROOT` / `NETITH_DATA_DISK` unset; imported `scripts.netith_paths` from root and from `submission/` | root: `REPO_ROOT=/Volumes/Mac DS/subject10`, `DATA_ROOT=/Volumes/Mac DS/data`; submission: `REPO_ROOT=/Volumes/Mac DS/subject10/submission`, `DATA_ROOT=/Volumes/Mac DS/data`; sentinel checks true for GDSC2, PSet_CTRPv2 and TCGA Xena; `/Volumes/*/data` candidates were `/Volumes/Mac DS/data` and `/Volumes/microsd/data`, selected the sentinel-bearing Mac DS |
| figure discovery | Rscript list.files with each runner's actual pattern | **FAIL — see below** |

No `__pycache__` or `.pytest_cache` remains after cleanup. The first pytest attempt (`pytest_initial_PYTHONPATH_failure.log`, exit 1) failed before project tests ran because inherited `PYTHONPATH` pointed to an incompatible Hermes Python 3.14 environment; the clean-environment rerun above is the project result.

## 3. Tier 1 failure: figure discovery in formal submission

Root runner and submission runner:

- canonical root `code/R/run_all.R:101`: `pattern = "^fig.*\\.R$"` → matches **19/19** root figure scripts (`fig01_definition.R` … `figS15_calibration.R`).
- formal submission `submission/code/R/24_run_all.R:101`: **same old pattern** `"^fig.*\\.R$"` → matches **0** files because submission figures are renamed to `01_fig1_definition.R` … `19_figS15_calibration.R`.
- The expected renamed pattern `^[0-9]{2}_fig.*\\.R$` matches 19/19 submission figure files.

Cause: the A2 audit classified the submission-side regex/logic update as a declared rename consequence, but the exporter copied canonical `run_all.R` content unchanged; the canonical root still carries old figure names and old regex. Therefore formal export produced a submission runner that cannot discover its 19 figures. This is a real Tier 1 failure; root `run_all.R` itself discovers all 19 (old names), but the release snapshot does not.

## 4. Gate status

**A4 Tier 1 is NOT all green.** pytest, consistency, path resolution and manifest checks pass, but the required `24_run_all.R` figure-discovery check fails (0/19) in `submission/`. Per instructions, stop at A4 gate; **do not proceed to A5**, do not push or publish. Proposed follow-up requiring approval: make the canonical runner pattern accept both old root names and numbered export names (e.g. `^([0-9]{2}_)?fig.*\\.R$`) or align canonical root figure names and re-export, then rerun A4 figure-discovery and re-export checks. `submission/` has already been formally overwritten with the committed A3 snapshot as authorized, but is currently blocked for release until this is fixed.
