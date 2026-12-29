# NetITH — standardized submission package

NetITH is a clipped spectral-entropy descriptor of transcription-factor (TF) regulatory networks. This package contains the curated, GitHub-ready code, documentation, small data inputs, formal figures and manuscript deliverables for the paper:

> **NetITH, a transcription-factor network entropy score, shows lineage- and readout-dependent drug associations: a boundary characterization and provisional audit checklist**

Authors: Qingqing Mo, Pingbo Chen, Cheng Xu, Ya Wang, Ting Hu, Qian Sun, Tao Zhu (corresponding: zhutao@tjh.tjmu.edu.cn, Tongji Hospital, Tongji Medical College, HUST).

Repository: <https://github.com/tjogzt/netith> · Archive: DOI 10.5281/zenodo.25721367 (v5.9) · License: MIT.

## 1. Scope of this directory

This repository root is the **canonical release tree** prepared from the working repository. The working tree (`code/`, `scripts/`, `results/`, `release/`) is preserved for provenance; `release/` is a superseded 2026-09 snapshot and is not part of this package. Historical/exploratory code (`scripts/archive/`) and large raw matrices are intentionally excluded (see `docs/INCLUSION_EXCLUSION.md`).

## 2. Directory layout

```
netith/
├── README.md                     This file
├── CITATION.cff                  Citation metadata
├── LICENSE                       MIT licence
├── environment.yml               Conda environment (Python 3.12)
├── MANIFEST.md                   Full file manifest (path, bytes, sha256)
├── code/
│   ├── R/                        Numbered R analysis chain (01–23, 24_run_all.R) + 00_global_config.R
│   │   └── figures/              Numbered figure scripts (01_fig1 … 19_figS15)
│   └── python/01_graphical_abstract.py
├── scripts/
│   ├── netith_paths.py           Portable path resolution (library; import name preserved)
│   ├── 00_data/                  Data preparation
│   ├── 01_core/                  NetITH computation and primary analyses
│   ├── 02_controls/              Construct controls, null models, sensitivity analyses
│   ├── 03_drugs_ner/             Drug/CRISPR/NER analyses
│   ├── 04_singlecell/            Single-cell analyses
│   ├── 05_replications/          Independent cohort replications
│   ├── 06_spatial/               Spatial transcriptomics
│   ├── 07_clinical/              Clinical analyses
│   ├── 08_tests/                 Consistency checks and build utilities
│   └── P01_supplement/           Additional SI analyses
├── src/                          Importable Python library (`network_entropy`, etc.)
├── tests/                        Unit tests (32 tests)
├── data/                         Small public inputs (CollecTRI snapshot), registry and README
├── figures/                      Formal manuscript figures (Fig 1–4, Fig S1–S17; PDF + PNG)
├── manuscript/                   Final PDFs and submission-facing text assets
├── results/                      Small canonical result anchors (`master_results.yaml`, focused gene set)
└── docs/                         Workflow, data configuration, mapping, validation, inclusion/exclusion
```

## 3. Naming rules

- **Analysis and workflow scripts** use the pattern `NN_<short_english_function>.<ext>`; the two-digit prefix is the module-local execution/reading order within a directory.
- **Importable library modules** (`src/network_entropy/*.py`, `src/benchmarking/*.py`, `src/grn_inference/*.py`, `src/visualization/*.py`, `tests/*.py`, `scripts/netith_paths.py`, `scripts/05_replications/replication_common.py`, `code/R/00_global_config.R`) keep legal importable/config names. Python module names cannot begin with a digit, and these modules are imported by name.
- **Figure scripts** keep the figure identity after the numeric prefix: `01_fig1_definition.R` … `04_fig4_ner_hypothesis.R`, `05_figS1_spatial.R` … `19_figS15_calibration.R`.
- The complete old → new mapping is in `docs/FILE_RENAMING_MAP.md`.

## 4. Data and configuration

- Small inputs in `data/`: `collectri_network.csv` (42,990 signed TF–target interactions), `dataset_registry.json` (17 datasets, scan 2026-12-24), `README.md`, `processed/tcga_immune_genes_tpm.csv`.
- Large raw datasets are not redistributed. Python resolves the external data root through `scripts/netith_paths.py`: `NETITH_DATA_ROOT` → mounted `data/` containing known sentinels (e.g. `/Volumes/Mac DS/data`, or any `/Volumes/*/data` volume with expected raw inputs) → `<repo>/data`. R resolves the mount through `NETITH_DATA_DISK` in `code/R/00_global_config.R` (same generic mount scan).
- Every configuration item (dataset path, source, reader, default, missing handling, dynamic variable, confirmation status) is listed in `docs/CONFIGURATION_INVENTORY.md`. Items whose source or missing-data rule could not be confirmed are marked **TO BE CONFIRMED** and were not modified.
- Random seeds are kept in code as allowed constants: `SEED = 49` (R global config) and `SEED = 42` in the Python NER/drug modules.

## 5. Pipeline order

1. `scripts/00_data/01_preprocess_data.py` — expression preprocessing.
2. `scripts/01_core/` — NetITH computation and primary analyses: `03_gdsc_drug_sensitivity.py`, `15_tcga_validation.py`, `07_largescale_netith.py`, `08_meta_analysis.py`, `14_tcga_survival_netith_vs_tmb.py`, etc.
3. `scripts/02_controls/` — construct controls and sensitivity analyses (any order; each writes to `results/control/`).
4. `scripts/03_drugs_ner/` — drug/CRISPR/NER analyses.
5. `scripts/04_singlecell/`, `scripts/05_replications/`, `scripts/06_spatial/`, `scripts/07_clinical/` — platform extensions and replications.
6. `code/R/24_run_all.R` — master runner for the R chain, replication scripts and all figures (`code/R/figures/01_fig1_definition.R` … `19_figS15_calibration.R`).
7. Additional R analyses: `code/R/19_readout_panels.R`, `20_random_subnetwork_control.R`, `21_tcga_continuous_meta.R`, `22_doubling_time_adjustment.R`, `23_ctrp_gr_metrics.R`.
8. `python3 scripts/08_tests/11_verify_consistency.py` — dual-mode consistency check: with a `results/submission/` archive it runs the full 32-check audit (`ALL CONSISTENCY CHECKS PASSED`); in a clean release checkout without the archive it runs 5 release self-checks over `MANIFEST.md`, `master_results.yaml` and core root files, prints the 32 archive-dependent checks as `[SKIP]`, and ends with `RELEASE SELF-CHECKS PASSED`.

## 6. Basic validation (run from this directory)

```bash
python3 -m pytest tests/ -q                 # 32 passed
python3 -m compileall -q code scripts src tests
python3 -c "from scripts.netith_paths import REPO_ROOT, DATA_ROOT; print(REPO_ROOT, DATA_ROOT)"
Rscript -e 'source("code/R/00_global_config.R"); cat("R_CONFIG_OK\n")'
Rscript -e 'fs <- c(list.files("code/R", pattern="[.]R$", full.names=TRUE), list.files("code/R/figures", pattern="[.]R$", full.names=TRUE)); for (f in fs) parse(f); cat("R_PARSE_OK\n")'
```

A full pipeline rerun additionally needs the external datasets listed in `data/dataset_registry.json` and the archived intermediate result directories (`results/`); those are not redistributed here. See `docs/VALIDATION_LOG.md` for the recorded results in this package.

## 7. Figures and manuscript

- `figures/` — formal figures generated by the code: main Fig. 1–4 and Supplementary Fig. S1–S17 (PDF and PNG; 42 files); 29 SI notes and 30 numbered SI tables.
- `manuscript/` — `MANUSCRIPT_DRAFT.pdf`, `Supplementary_Information.pdf`, `Cover_Letter.pdf`, `graphical_abstract.pdf/.png`, `eTOC_blurb.md`, `REPORTING_SUMMARY.md`, `Author_Biosketches.md`.
- The manuscript text mentions a few original R script names (e.g. `code/R/19_readout_panels.R`, `22_doubling_time_adjustment.R`, `23_ctrp_gr_metrics.R`); these names are unchanged in the R chain. Any other renamed script is mapped in `docs/FILE_RENAMING_MAP.md`.

## 8. Citation and licence

Cite the paper and the Zenodo archive (DOI 10.5281/zenodo.25721367, v5.9). Code is released under the MIT licence (`LICENSE`).
