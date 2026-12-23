# A0 Freeze Audit — NetITH unified execution (2026-12-24)

Scope: read-only baseline freeze before workflow A changes. No code was modified, no files were moved, and no project analysis code was run.

## 1. Repository baseline

| Item | Value |
|---|---|
| Project root | `/Volumes/Mac DS/subject10` |
| Active branch | `merge-p01-2026-11` |
| HEAD | `25c8597581875464420e56b356f5cdac644d8c30` (`Add standardized submission package and clean workspace caches`) |
| Rollback tag | `a0-freeze-2026-12-24` (created at HEAD before A1) |
| Working tree before A0 report | clean except untracked `docs/UNIFIED_EXECUTION_CHECKLIST_2026-12-24.md` |
| Repository disk size | ~18 GB (includes local external-result working tree; not part of the release package) |

## 2. Frozen file inventory

| Tree | Code files (`.py/.R/.sh`) | Lines | Notes |
|---|---:|---:|---|
| Root working tree (`code/`, `scripts/`, `src/`, `tests/`; excludes `scripts/archive/`, `release/`, `.checkpoint/`) | 170 | 36,345 | canonical editing source per D1 |
| `submission/` | 169 | 36,179 | export snapshot |
| Difference | 1 | — | exactly `src/network_entropy/simulate.py` (present in root, excluded from `submission/`) |

- 169/169 `submission/` code files mirror root-tree code files by function; only **39 pairs** are byte-identical after the previous header/numbering/path edits (remaining **130 pairs** to be normalized-AST audited in A2).
- `v5.8` remote branch currently tracks both trees: `git ls-tree` counts — `submission/` 252 files, `scripts/` 178, `code/` 46, `release/` 241, `src/` 14, `tests/` 3. `main` remains `6295f82e5da88d2b4ea46af85aa3c7d173f4411e` (v5.7).
- `submission/` total files on disk: 252 (including `MANIFEST.md`; 251 manifest entries).

## 3. Static audit findings (read-only, 2026-12-24)

| Dimension | Root working tree (170 code files) | `submission/` (169 code files) |
|---|---:|---:|
| Files containing personal name / email / account (`Tao Zhu`, `zhutao`, `tjogzt`, `@tjh...`) | 126 files / 129 occurrences | 169 files / 173 occurrences |
| Files containing institution (`Tongji`, `Huazhong`, `HUST`, `Wuhan`) | 125 / 375 | 169 / 507 |
| Files containing journal words (`Patterns`, `Briefings in Bioinformatics`, `Cell Press`, etc.) | 4 / 5 | 3 / 4 |
| Files containing `/Users/taozhu` or `/Users/` path | 1 / 1 | 1 / 1 |
| Files containing CJK characters | 1 / 58 — `scripts/08_tests/compare_manuscript_numbers.py` | 1 / 58 — `08_tests/02_compare_manuscript_numbers.py` |
| Files containing simulation/synthetic/mock terms | 9 / 40 | 8 / 29 |
| Files containing random/seed calls | 62 / 253 | 61 / 230 |
| Files containing `/Volumes/` candidate-path strings | 3 / 11 | 3 / 11 |
| `submission/` docs containing personal/institution data | — | 4 files: `README.md`, `CITATION.cff`, `manuscript/REPORTING_SUMMARY.md`, `manuscript/Author_Biosketches.md` (retained per D3) |

- Duplicate function-name highlights (root tree, AST): `main` ×41, `load_data` ×6, `norm` ×6, `vn_entropy` ×5, `load_ic50` ×5, `parse_series_matrix` ×4, `netith_of` ×3, `netith_scores` ×3, `load_collectri` ×3, `load_expression` ×3, `rewire_preserving` ×2, `netith_from_edges` ×2.
- Near-duplicate file pair: `scripts/02_controls/run_construction_selection_splits.py` vs `run_construction_selection_splits_full_menu.py` (line-set Jaccard 0.85; full-menu adds the normalized-symmetric candidate and separate output suffixes).
- `src/network_entropy/simulate.py` has no active importer (reverse-reference audit); `scripts/03_drugs_ner/run_crispr_causality.py` contains explicit simulated CRISPRi (`knockdown_factor = 0.5`).

## 4. Pre-existing evidence (not rerun in A0)

- `results/data_verification_report.md`: OK 120 / ≈25 / UNVERIFIED 3 (historical automated report; not current acceptance evidence).
- Prior historical checks: `pytest` 32 passed, `verify_consistency.py` 32/32, `SHA256_MANIFEST.txt` 179 entries (all recorded before this A0; to be rerun only under D4 Tier 1 authorization).
- `data/dataset_registry.json`: 17 datasets — 11 present, 6 absent (`TCGA pan-cancer`, `CTRPv2`, `DepMap 26Q1 Chronos`, `DrugComb v1.4`, `GSE131907`, `Visium/Xenium`), to be marked `BLOCKED_DATA_UNAVAILABLE` in the dependency table (D6).

## 5. A0 verdict

Baseline frozen at `25c8597` with tag `a0-freeze-2026-12-24`. No stop condition triggered at A0 (no non-declared transformations assessed yet; A2 audit pending). Proceed to A1 on the canonical root tree only, then export and audit differences before replacing `submission/`.
