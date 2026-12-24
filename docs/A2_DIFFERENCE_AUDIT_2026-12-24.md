# A2 normalized difference audit — 130 non-byte-identical pairs

Date: 2026-12-24. Baseline: `25c8597` / tag `a0-freeze-2026-12-24` (root canonical tree at A0) versus current `submission/`. Pairing uses `docs/submission_package/FILE_RENAMING_MAP.md` (120 renamed files) plus unchanged relative paths (49 files). Full machine-readable classification: `docs/A2_PAIR_CLASSIFICATION_2026-12-24.csv` (169 rows).

## Method

1. Build the 169 root↔submission pairs (169 submission code files; all mapped).
2. Compare byte hashes at A0: **39 byte-identical / 130 non-byte-identical**.
3. For the 130 differing pairs, strip the declared module/header block (Python module docstring ignored via AST; R leading header comment block stripped), then compare Python AST dumps / R normalized body text. Script-name references in comments/docstrings use the declared rename map; any remaining difference was inspected hunk-by-hunk manually.
4. A pair is **declared** only if every differing hunk is one of: header/author metadata, declared old→new script rename reference, or a rename-consequent update recorded in `VALIDATION_LOG.md`. Everything else would be **NON-DECLARED** and would stop the audit.

## Result

| Classification (baseline 130) | Pairs |
|---|---:|
| Normalized-equal after header/rename stripping | 124 |
| Declared exception after manual hunk review | 6 |
| **NON-DECLARED** | **0** |

(Plus 39 baseline byte-identical pairs = 169/169 accounted for.)

### Six declared exceptions (manual review)

| Pair (root → submission) | Difference | Classification / evidence |
|---|---|---|
| `code/R/07_tcga_jun_fixed_network.R` → same | 2 comment references updated to numbered script names (`13_tf_combinatorial.py`, `15_tcga_validation.py`) | Declared rename reference |
| `code/R/11_amplitude_equalized_null.R` → same | 1 comment reference to `12_control_random_graph_null.py` | Declared rename reference |
| `code/R/run_all.R` → `code/R/24_run_all.R` | Header/usage name; figure discovery regex `^fig.*\.R$` → `^[0-9]{2}_fig.*\.R$` | Declared rename; explicitly recorded in `submission/docs/VALIDATION_LOG.md` item 3; figure rename rows in `FILE_RENAMING_MAP.md` |
| `scripts/01_core/run_tcga_survival_netith_vs_tmb.py` → `14_tcga_survival_netith_vs_tmb.py` | One function-docstring reference to `15_tcga_validation.py` | Declared rename reference |
| `scripts/02_controls/run_descriptor_census.py` → `14_descriptor_census.py` | Usage line + docstring references to numbered scripts | Declared rename reference |
| `scripts/03_drugs_ner/ext_d1_directlingam_sensitivity.py` → `03_ext_d1_directlingam_sensitivity.py` | Adds `Author`/`Created` header fields; comment/docstring/JSON `method` string references to `02_ext_d1_directlingam_sensitivity.py` | Declared header completion (49 files, `CODE_COMMENT_AUDIT.md`) + declared rename reference |

No code-logic, numerical, parameter, data-path-algorithm or output-value edits were found outside these declared transforms. `A2` does not decide non-declared items because none were found.

## Current canonical tree → current submission (post-A1)

After A1, 11/169 pairs differ under the same normalized comparator; all 11 are accounted for by the six baseline declared exceptions plus five A1-declared changes (recorded in `A1_ACCEPTANCE_REPORT_2026-12-24.md`):

| Additional post-A1 pair | Declared A1 change |
|---|---|
| `code/R/00_global_config.R` | Removed personal disk name; generic `/Volumes/*` scan |
| `scripts/netith_paths.py` | Same path-generalization change |
| `scripts/03_drugs_ner/06_crispr_causality.py` | `SYNTHETIC` header/log/output column for in-silico CRISPRi |
| `scripts/08_tests/01_build_submission_pdfs.py` | `NETITH_XELATEX` env / system xelatex fallback |
| `scripts/08_tests/02_compare_manuscript_numbers.py` | English-only report output (CJK removed) |

A2 audit conclusion: **130/130 baseline differing pairs are declared; 0 non-declared. No stop condition triggered in the 130-pair audit.**

## Export-side finding to resolve before formal overwrite

The dry-run export (see `A2_ACCEPTANCE_REPORT_2026-12-24.md`) reveals that canonical root has **49/169 code files missing the five required header fields** that the submission copies had received in the previous round (headers were completed in `submission/` only, per `CODE_COMMENT_AUDIT.md`). A dry-run from canonical root therefore currently has 120/169 complete headers. This is an A3 header-completion item, not a non-declared code transformation; **do not overwrite `submission/` until the headers are restored in canonical root (or an approved export rule carries them).**
