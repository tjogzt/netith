# A1 Acceptance Report — identity, config, synthetic-data and workspace cleanup

Date: 2026-12-24. Branch: `a1-identity-and-config-2026-12-24` (created from `a0-accepted-2026-12-24`; base commit `25c8597`). Scope: canonical root tree only. `submission/` was not modified (verified: `git diff a0-accepted-2026-12-24..HEAD -- submission` is empty).

## 1. Commits in this A1 batch

| Batch | Commit | Message | Files |
|---|---|---|---|
| A0 docs | `3ac2060` | A0 acceptance: record unified checklist and freeze audit | 2 docs |
| A1a | `acc5237` | A1a: anonymize code headers and personal paths | 128 files |
| A1b | `f327b77` | A1b: translate manuscript-check report output to English | 1 file |
| A1c | `461891a` | A1c: archive simulate module and label synthetic procedures | 5 files + 1 doc |
| A1d | `2efb648` | A1d: add dataset-claim dependency table and fix registry categories | 5 files |

## 2. Identity cleanup (scripted whitelist; no blind sed)

- Replacement applied only to exact header-author lines matching `Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST` (125 lines, 125 files). Replacement value: `NetITH Project Team`. No other author names or citation comments were touched.
- Sample diff (`code/R/01_data_import.R` and 4 other files):

```diff
-# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
+# Author  : NetITH Project Team
```

- Additional identity/path fixes:
  - `code/python/graphical_abstract.py`: removed "Cell Press" from docstring/comment (2 occurrences).
  - `scripts/08_tests/build_submission_pdfs.py`: replaced the `/Users/taozhu/texlive/...` fallback with `NETITH_XELATEX` environment override / system `xelatex`.
  - `scripts/netith_paths.py`, `code/R/00_global_config.R`: removed the personal disk name `/Volumes/tjogzt4T`; external roots now scan `/Volumes/*` (plus the known `/Volumes/Mac DS` mount) with the same sentinel checks.
  - `README.md`, `data/README.md`, `code/R/README.md`, `scripts/08_tests/tex/README.md`: path descriptions updated to the generic `/Volumes/*` resolution; no personal disk/username path remains.
- Before → after hits in canonical root active code:

| Pattern | Before (A0, 170 files) | After (169 files; `scripts/archive/` excluded) |
|---|---:|---:|
| Personal name / email / account (`Tao Zhu`, `zhutao`, `tjogzt`, `@tjh...`, ORCID) | 126 files / 129 occ | **0 / 0** |
| Institution (`Tongji`, `Huazhong`, `HUST`, `Wuhan`) | 125 / 375 | **0 / 0** |
| `/Users/taozhu` or `/Users/` | 1 / 1 | **0 / 0** |
| Journal names (case-sensitive `Cell Press`, etc.) | 2 actual lines (A0 case-insensitive count 4) | **0** |
| CJK characters | 1 file / 58 occ | **0 / 0** |
| Header Author field | 125 `Tao Zhu...` | 125 `NetITH Project Team` (124 active + 1 archived `simulate.py`) |

- Note: `reviews/` and historical `docs/CODE_REVIEW_PLAN.md` remain untouched as provenance; they are not code and are not part of `submission/`.

## 3. English-only code output

`scripts/08_tests/compare_manuscript_numbers.py`: 3 output lines converted to English (report title, description, table header). Field order and extracted numbers unchanged. CJK scan over canonical root active code = 0.

## 4. Simulated/synthetic data disposition

- `src/network_entropy/simulate.py` → `scripts/archive/simulate.py` (git mv); reverse-reference grep over active code shows no importer; not in `submission/`.
- `scripts/03_drugs_ner/run_crispr_causality.py`: header `Synthetic note`, print marker `[SYNTHETIC]`, and output column `perturbation_type = SYNTHETIC_in_silico_CRISPRi_50pct`.
- `tests/test_netith.py`, `tests/test_von_neumann.py`: headers mark inputs as `SYNTHETIC test fixtures only`.
- `src/network_entropy/therapy_optimizer.py`: header marks knockdown as SYNTHETIC in-silico optimisation.
- Documented in `docs/SYNTHETIC_PROCEDURES.md` (file head / output / docs three-place labelling).

## 5. Missing-dataset dependency table and registry

- Added `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`: 17 datasets → primary scripts → manuscript/SI claim area → handling. Six absent datasets marked `BLOCKED_DATA_UNAVAILABLE`:
  - D03 TCGA pan-cancer (Xena), D12 CTRPv2, D13 DepMap 26Q1 Chronos, D14 DrugComb v1.4, D15 GSE131907, D16 10x Visium/Xenium.
- `data/dataset_registry.json` `by_category` now covers all 17 entries exactly once: committed 1, local_external 11 (+DrugComb, GSE115978), external_disk 5 (+DepMap Chronos, GSE131907, Visium/Xenium); all_found still 11.
- `data/README.md` now states the 11/17 availability status and acquisition routes for the six absent datasets.
- No simulated/imputed value substituted for any missing dataset.

## 6. Build/temporary artifact cleanup (deleted paths)

Deleted 21 paths (all build caches/logs; no analysis result files):

```text
release/tests/.pytest_cache
results/biohex_task3_2026-11-28/biohex_run3.log
results/biohex_task4_2026-11-28/biohex_run4.log
results/biohex_task2_2026-11-28/biohex_run2.log
results/submission/latex_final/MANUSCRIPT.log
results/submission/latex_final/MANUSCRIPT.aux
results/submission/latex_final/SI.log
results/submission/latex_final/Cover_Letter.log
results/submission/latex_final/Cover_Letter.aux
results/submission/latex_final/SI.aux
results/submission/latex_final/MANUSCRIPT.out
results/submission/latex_final/Cover_Letter.out
results/submission/latex_final/SI.out
results/submission/Cover_Letter.log
results/submission/Cover_Letter.aux
results/submission/texput.log
results/submission/Supplementary_Information.aux
results/submission/Supplementary_Information.log
results/submission/MANUSCRIPT_DRAFT.log
results/submission/MANUSCRIPT_DRAFT.aux
results/biohex_task_2026-11-28/biohex_run.log
```

Post-clean scan for `*.aux`, `*.log`, `*.out`, `texput.log`, `__pycache__`, `.pytest_cache`, `.DS_Store` outside `submission/`, `.checkpoint/` and `.git/` = 0 hits.

## 7. Static verification (no project analysis code run)

- Python AST parse: 124 active `.py` files parsed, 0 errors.
- R parse: 42 R scripts (`code/R/*.R` + `code/R/figures/*.R`), `R_PARSE_OK 42`.
- Path resolver smoke: `scripts.netith_paths` imports; `REPO_ROOT=/Volumes/Mac DS/subject10`, `DATA_ROOT=/Volumes/Mac DS/data`.
- Identity/CJK scan after cleanup: 0 hits in active canonical code.
- `submission/` diff: empty.
- No `pytest`, no `verify_consistency.py`, no analysis scripts executed in A1.

## 8. A1 gate status

A1 changes are complete and committed; static scans pass. Stop here for A1 acceptance. A2 (130-pair normalized diff audit, export, manifest) has **not** started. Tier 1 run authorization remains for A4.
