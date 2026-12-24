# A4 repair round and Tier 1 recheck report

Date: 2026-12-24. Branch: `a1-identity-and-config-2026-12-24`. Root fix commit: `20ddce2` (`A4 fix: dual-name figure glob, functional imports, dataset reconciliation`). Re-export overwrite commit: `463673a` (`A4 fix export: re-export submission with dual-name compatibility and data reconciliation`). `submission/` was overwritten only after the fix export verified; no A5 action taken.

## 1. Figure discovery repair

- Canonical root `code/R/run_all.R:101` pattern changed to:
  `^([0-9]{2}_)?fig.*\.R$`
- The same pattern was exported into `submission/code/R/24_run_all.R`.
- Root discovery = **19/19** old-style names (`fig01_definition.R` … `figS15_calibration.R`).
- Submission discovery = **19/19** numbered names (`01_fig1_definition.R` … `19_figS15_calibration.R`).

## 2. Full old-filename reference scan

Scanned all 169 code files in the export tree against the 120 old basenames in `docs/submission_package/FILE_RENAMING_MAP.md`:

| Occurrence class | Count (lines) |
|---|---:|
| Comment (`# ...`) | 10 |
| Docstring / module docstring | 97 |
| Non-docstring string literal | 4 |
| Executable code line (R/Python/Shell) | 0 |

The 4 remaining non-docstring string literals are all deliberate dual-name compatibility or metadata:

1. `scripts/02_controls/23_null_activity_500.py` — loader candidates `("run_descriptor_census.py", "14_descriptor_census.py")`
2. `scripts/02_controls/11_control_netith_census_rewire_null.py` — same dual-name loader
3. `scripts/02_controls/22_nomogram_bootstrap.py` — loader candidates `("scripts/07_clinical/run_nomogram.py", "scripts/07_clinical/05_nomogram.py")`
4. `scripts/03_drugs_ner/03_ext_d1_directlingam_sensitivity.py` — JSON `method` text names both old and exported validation script

No single-name functional old reference remains. Additional functional fixes required to make those dual-name loaders actually work:

- `run_null_activity_500.py` and `run_control_netith_census_rewire_null.py` now load the descriptor-census module via `importlib.util` from either filename (previously `from run_descriptor_census import ...` would fail in the exported tree where the file is `14_descriptor_census.py`).
- `run_nomogram_bootstrap.py` now loads the nomogram helper from either `scripts/07_clinical/run_nomogram.py` or `05_nomogram.py` (previously imported `run_nomogram` from `scripts`, which did not match the file's actual location).
- `scripts/07_clinical/run_nomogram.py` gained the missing module-level `import os` required by its `DATA_ROOT` initialization; import of both helper modules was verified in root and in the export tree (`LOAD_OK`, `EXPORT_LOAD_OK`).
- The `ext_d1_directlingam_sensitivity.py` method string now names both `ext_d1_causal_validation.py` and `02_ext_d1_causal_validation.py`.

## 3. Dataset reconciliation against `/Volumes/Mac DS/data`

Observed files (stat size):

| Dataset | Observed path | Size | Registry result |
|---|---|---:|---|
| TCGA pan-cancer (Xena) | `/Volumes/Mac DS/data/xena/tcgapancan/` (40G dir); key `EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz` | 331,000,731 B | `exists: true`, path `$NETITH_DATA_ROOT/xena/tcgapancan/` |
| CTRPv2 PharmacoSet | `/Volumes/Mac DS/data/PSet_CTRPv2.rds` | 40,707,609 B | `exists: true`, path `$NETITH_DATA_DISK/data/PSet_CTRPv2.rds` |
| DepMap 26Q1 Chronos | `/Volumes/Mac DS/data/CRISPRGeneEffect.csv` | 440,646,050 B | `exists: true`, path `$NETITH_DATA_ROOT/CRISPRGeneEffect.csv` |
| GSE131907 lung scRNA | `/Volumes/Mac DS/data/geo/GSE131907/` (4.6G dir); annotation 1.8M, normalized log2TPM 2.9G, raw UMI 390M | — | `exists: true`, path `$NETITH_DATA_ROOT/geo/GSE131907/` |
| 10x Visium/Xenium spatial | `/Volumes/Mac DS/data/GraphHMM/processed/multi_cancer/BRCA_standardized.h5ad` | 353,471,645 B | `exists: true`, path `$NETITH_DATA_ROOT/GraphHMM/processed/multi_cancer/BRCA_standardized.h5ad` |
| DrugComb v1.4 | not found under `/Volumes/Mac DS/data` or `/Volumes/microsd/data` | — | remains `exists: false` / `BLOCKED_DATA_UNAVAILABLE` |

Result: **16/17 datasets are present**, not 11/17; only DrugComb v1.4 remains absent. `data/dataset_registry.json` now has `exists: true` for the five verified datasets, `all_found` length 16, updated paths, and updated note/scan time. `data/README.md` and `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md` now state 16/17 present and only D14 DrugComb blocked; the other five rows are `PRESENT (external disk)` and still require Tier 2 authorization for any rerun. This is a material correction for the manuscript limitation wording: prior "six missing" scope is no longer accurate; five are present on the external disk.

## 4. Re-export overwrite

- Fix export compared with prior submission: 9 non-manifest changes + manifest = 10 modified, 0 added, 0 deleted:
  `code/R/24_run_all.R`, `data/README.md`, `data/dataset_registry.json`, `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`, `scripts/02_controls/11_control_netith_census_rewire_null.py`, `scripts/02_controls/22_nomogram_bootstrap.py`, `scripts/02_controls/23_null_activity_500.py`, `scripts/03_drugs_ner/03_ext_d1_directlingam_sensitivity.py`, `scripts/07_clinical/05_nomogram.py` (+ `MANIFEST.md`).
- `submission/MANIFEST.md`: 253 entries; recomputed bytes/SHA-256 = **0 mismatches**; paths match actual files; total 254 files including manifest.
- Old submission backed up to `.checkpoint/submission_pre_a4fix_20261224_153552`; committed re-export as `463673a`.

## 5. Tier 1 recheck (all green)

Logs: `results/a4_tier1_recheck_20261224_153625/`.

| Check | Result |
|---|---|
| pytest canonical root | **32 passed, 12 warnings**, exit 0 |
| pytest formal submission | **32 passed, 12 warnings**, exit 0 |
| `verify_consistency.py` (root) | **32 checks, 0 problems; ALL CONSISTENCY CHECKS PASSED**, exit 0 |
| path resolver (root and submission; env unset) | both `DATA_ROOT=/Volumes/Mac DS/data`; root `REPO_ROOT=/Volumes/Mac DS/subject10`; submission `REPO_ROOT=/Volumes/Mac DS/subject10/submission`; GDSC2/CTRPv2/TCGA sentinels true |
| figure discovery root | **19/19** |
| figure discovery submission | **19/19** |
| old-name scan | 0 executable old-name lines; 4 dual-name string literals only |
| caches after checks | no `__pycache__` / `.pytest_cache` remaining |

## 6. Gate status

A4 recheck is **all green**; stop at A4 recheck gate. `submission/` and canonical root fix are committed; no A5 branch, push, or Zenodo action has been taken. Dataset reconciliation must be propagated to the manuscript limitation line by the manuscript workstream before submission; only DrugComb v1.4 is still missing.
