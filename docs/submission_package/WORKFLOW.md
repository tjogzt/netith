# Workflow and pipeline order

All paths below are relative to the package root. Script names follow the numbered convention in `README.md`; the old → new mapping is in `docs/FILE_RENAMING_MAP.md`.

## 1. Inputs and environment

- Small committed inputs: `data/collectri_network.csv` (42,990 signed TF→target edges), `data/processed/tcga_immune_genes_tpm.csv`.
- External data roots are resolved by `scripts/netith_paths.py` (Python) and `code/R/00_global_config.R` (R). Do not hard-code a project path; set `NETITH_DATA_ROOT` (Python) or `NETITH_DATA_DISK` (R) when the datasets are on another disk.
- Python environment: `conda env create -f environment.yml && conda activate netentropy` (tested with Python 3.12).

## 2. Stage order

1. **Data preparation** — `scripts/00_data/01_preprocess_data.py`.
2. **Core NetITH analyses (Python)** — `scripts/01_core/03_gdsc_drug_sensitivity.py`, `15_tcga_validation.py`, `07_largescale_netith.py`, `08_meta_analysis.py`, `14_tcga_survival_netith_vs_tmb.py`; remaining files in `scripts/01_core/`.
3. **Construct controls** — `scripts/02_controls/` (null models, scalar baselines, purity/depth, lineage adjustment, Laplacian normalization, construction-selection splits, descriptor census, calibration).
4. **Drug/CRISPR/NER analyses** — `scripts/03_drugs_ner/` (causal checks, DepMap dependency, DrugComb concordance, TF mediation).
5. **Platform extensions** — `scripts/04_singlecell/`, `scripts/05_replications/`, `scripts/06_spatial/`, `scripts/07_clinical/`.
6. **R chain and figures** — `Rscript code/R/24_run_all.R`; it runs `code/R/02_netith_core.R` … `23_ctrp_gr_metrics.R`, the Python replication chain, and all figure scripts `code/R/figures/01_fig1_definition.R` … `19_figS15_calibration.R`.
7. **Additional R analyses** — `code/R/19_readout_panels.R`, `20_random_subnetwork_control.R`, `21_tcga_continuous_meta.R`, `22_doubling_time_adjustment.R`, `23_ctrp_gr_metrics.R`.
8. **Consistency checks** — `python3 scripts/08_tests/11_verify_consistency.py` (32 checks; expected output `ALL CONSISTENCY CHECKS PASSED`).

## 3. Figure generation

Each script under `code/R/figures/` writes one main or supplementary figure (`figures/` holds the final PDF/PNG set). Figure identity is preserved in the filename after the numeric prefix (e.g. `01_fig1_definition.R`, `05_figS1_spatial.R`).

## 4. Reproducibility notes

- The canonical Python score is `src.network_entropy.netith.netith_bulk_entropy` (validates a square matrix, symmetrises `A + A.T`, fixes `normalize_laplacian=False`).
- Random seeds are fixed: R `SEED = 49`, Python NER/drug modules `SEED = 42`.
- Full reruns require the external datasets in `data/dataset_registry.json` plus archived intermediate result folders (`results/`), which are not redistributed here. See `docs/CONFIGURATION_INVENTORY.md` for their sources and confirmation status.
