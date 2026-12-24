# A3 acceptance report — canonical header backfill and verification

Date: 2026-12-24. Branch: `a1-identity-and-config-2026-12-24`; base after A2 `47476f4`. Scope: canonical root only; `submission/` untouched (`git diff 25c8597..HEAD -- submission` is empty). No project analysis code run.

## 1. The 49 missing-header files

Machine-readable list: `docs/A3_HEADER_BACKFILL_2026-12-24.csv` (49 rows: root file, submission copy, fields missing before A3, source decision). Summary of missing-field patterns:

| Missing fields in canonical root | Files |
|---|---:|
| Project, Author, Created, Inputs, Outputs | 29 |
| Project, Author, Created, Inputs | 7 |
| Author only | 5 |
| Project, Author, Created | 2 |
| Inputs, Outputs | 2 |
| Inputs only | 2 |
| Author, Created | 1 |
| Project, Author, Created, Outputs | 1 |
| **Total** | **49** |

All 49 were present as code files in both trees; submission copies had header fields completed in the previous round (some only by loose substring checks, not all explicit labels).

## 2. Backfill rules and result

- **Project**: `NetITH — spectral-entropy descriptor of transcription-factor networks` (constant, appended only where missing).
- **Author**: always `NetITH Project Team`; no personal name/institution/email copied from `submission/`.
- **Created**: copied from the corresponding submission header value; no default invented. Distribution: 39× `2026-12-23`, 5× `2026-11-30`, 3× `2026-09-10`, 1× `2026-08-18`, 1× `2026-08-23`.
- **Inputs / Outputs**: 40 missing Inputs fields and 32 missing Outputs fields were filled with code-checked explicit values; **no generic placeholder was copied**. Before filling, every value was checked against the script's actual read/write path strings; all path/filename tokens in the 72 explicit fields (40 Inputs + 32 Outputs) matched a literal string in the corresponding root script (0 unmatched). Six submission copies had missing fields themselves (5 missing Inputs, 1 missing Outputs); those were filled from the script's actual paths:
  - `submission/scripts/P01_supplement/01_fig_S16_gwps_bulk_crossval.py` — Inputs
  - `submission/scripts/P01_supplement/14_sr_fourtest.py` — Inputs
  - `submission/scripts/08_tests/01_build_submission_pdfs.py` — Inputs
  - `submission/scripts/02_controls/08_construction_selection_splits_full_menu.py` — Inputs
  - `submission/scripts/02_controls/07_construction_selection_splits.py` — Inputs
  - `submission/scripts/02_controls/02_assemble_descriptor_census.py` — Outputs

### Mismatches found in submission headers (flagged and not copied blindly)

| File | Submission placeholder (problem) | Code-checked value written to canonical root |
|---|---|---|
| `code/python/graphical_abstract.py` | “Dataset paths resolved through netith_paths.py…” — code reads **no dataset** (values embedded from manuscript/SI) | `Inputs : None (no dataset read; values embedded from manuscript/SI tables in this script)` |
| `scripts/08_tests/sweep_apple_double.sh` | “External datasets/downloads … Files downloaded/created under data/” — script only deletes `._*` sidecars | `Inputs : Repository working tree (AppleDouble ._* sidecar files only)`; `Outputs : None (deletes ._* sidecar files in place; no data outputs)` |
| `scripts/08_tests/build_submission_pdfs.py` | Inputs missing; Outputs said “result tables and figures” — actually reads markdown/TeX/figures and writes PDFs | `Inputs : results/MANUSCRIPT_DRAFT.md; results/submission/Supplementary_Information.md; results/submission/latex_header.tex; results/submission/figures/*.pdf; scripts/08_tests/tex/*`; `Outputs : results/submission/{MANUSCRIPT_DRAFT.pdf, Supplementary_Information.pdf}` |
| `scripts/08_tests/verify_consistency.py` | Generic dataset-paths placeholder — actually reads `master_results.yaml` + submission tables/manuscript sources and prints a report | `Inputs : results/master_results.yaml; results/submission/{source_data,tables,MANIFEST}/*; …`; `Outputs : stdout check report (no files written)` |
| `scripts/08_tests/regen_sha256_manifest.py` | Generic dataset placeholder — actually hashes `results/submission/**` + manuscript markdown | `Inputs : results/submission/** (package files, excluding build artifacts); …`; `Outputs : results/submission/SHA256_MANIFEST.txt` |
| `scripts/00_download_data.sh` | “External datasets/downloads described in the script” / “files under data/” — made explicit | `Inputs : External downloads described in the script (TISCH2, TCGA, cisTarget motif lists); no bundled raw data`; `Outputs : Downloaded files under data/raw/ and data/external/{cistarget,tcga}/` |
| `scripts/P01_supplement/*` (generic placeholders) | 23 P01 scripts had generic dataset/result pointers | Explicit inputs/outputs written from their actual `read_csv/read_h5ad/read_parquet` and `to_csv/json.dump/write_text/savefig` paths (see CSV) |

- **169/169** active canonical code files now carry all five explicit header labels (Project/Author/Created/Inputs/Outputs), verified by label regex over the first 90 lines.
- No personal name, institution, email or account path was introduced (identity scan = 0; CJK scan = 0).
- Only header/comment lines were inserted; Python AST comparison (module docstring stripped) shows **0 logic differences** across the 41 edited Python files; R (6 files) and shell (2 files) received comment blocks only.

## 3. Static verification

| Check | Result |
|---|---|
| Python AST parse (active `.py`) | 124 parsed, 0 errors |
| Python AST logic diff vs pre-A3 `47476f4` (41 edited files, docstring stripped) | 0 |
| R parse (`code/R/*.R` + `figures/*.R`) | `R_PARSE_OK 42` |
| Explicit header labels in canonical active code | 169/169 |
| Identity hits (`Tao Zhu`, `Tongji`, `HUST`, `zhutao`, `tjogzt`, `/Users/...`) | 0 |
| CJK hits in active code | 0 |
| `submission/` diff | empty |

## 4. New dry-run export and comparison

Output (new timestamp; current `submission/` still untouched):

`results/a3_dry_run_20261224_152510/submission/`

Command:

```bash
python3 scripts/08_tests/export_submission.py \
  --out results/a3_dry_run_20261224_152510/submission --compare
```

| Metric | Current `submission/` | A3 dry-run | Difference |
|---|---:|---:|---|
| Files excluding `MANIFEST.md` | 251 | 253 | +2 added, 0 removed |
| Changed files | — | — | 175 (169 code + 2 helper docs + 4 doc/data) |
| Identical files | — | — | 76 |
| Manifest entries | 251 | 253 | +2 |
| Total incl. `MANIFEST.md` | 252 | 254 | +2 |
| Code header coverage | 169/169 (loose labels; 49 not explicit before) | **169/169 explicit labels** | fixed |
| Manifest path/hash verification | — | **253/253 rows, 0 mismatches**; paths match real files | pass |
| Determinism (second fresh export) | — | `diff -rq` exit 0 (byte-identical) | pass |
| Identity/CJK in exported code | — | 0 / 0 | pass |

### Difference classification vs current submission

Normalized AST/R comparison of all 169 exported code files against current `submission/`: **11 differences**, exactly the already-declared set:

- 6 A2 baseline exceptions: `07_tcga_jun_fixed_network.R`, `11_amplitude_equalized_null.R`, `24_run_all.R`, `14_tcga_survival_netith_vs_tmb.py`, `14_descriptor_census.py`, `03_ext_d1_directlingam_sensitivity.py`.
- 5 A1 changes: `00_global_config.R`, `netith_paths.py`, `06_crispr_causality.py`, `01_build_submission_pdfs.py`, `02_compare_manuscript_numbers.py`.

No new A3 logic/string changes; A3 contributes header fields only. File-set additions remain the two approved A1 docs (`SYNTHETIC_PROCEDURES.md`, `DATASET_CLAIM_DEPENDENCY_2026-12-24.md`); removals = 0.

## 5. Gate status

A3 is complete: 49/49 headers backfilled, 169/169 explicit field coverage, static/identity/CJK checks pass, dry-run manifest and determinism pass, all differences vs current submission remain within declared A1/A3 scope. `submission/` has **not** been overwritten. Awaiting user approval for formal overwrite/commit and then A4 Tier 1.
