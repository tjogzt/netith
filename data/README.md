# Data

Only small, version-stable inputs are committed to this repository:

| File | Content | Checksum |
|---|---|---|
| `collectri_network.csv` | CollecTRI signed TF→target network snapshot (42,990 interactions; 982 TFs in our copy) | see `results/submission/SHA256_MANIFEST.txt` |
| `dataset_registry.json` | Registry of all datasets with versions and download metadata | — |

All other data are public from their source consortia and **must be downloaded**
before running the pipeline (sizes in the tens of GB):

- **GDSC2**: expression + IC50 from the GDSC portal (`GDSC2_IC50_all.csv`);
- **TCGA pan-cancer**: Xena TOIL RSEM TPM matrix and MC3 v0.2.8 non-silent mutations;
- **DepMap 26Q1**: Chronos gene-effect matrix (18,530 genes × 1,208 cell lines;
  SHA-256 e610a4cefb13a82b5b256b47eb08b63ff14843f8dbd0fb164bc0a32688e5b89e);
- **DrugComb v1.4**: Zenodo DOI 10.5281/zenodo.11102665 (`summary_table_v1.4.csv`);
- **GSE25066 / GSE131907**: GEO;
- **IMvigor210**: NCT02108652 companion RNA-seq;
- **10x Visium (BRCA, OV) and Xenium (breast IDC)**: public 10x sections;
- **PRISM Repurposing 19Q4 secondary screen**: `data/external/prism/PRISM_log2AUC.csv` (log2 AUC matrix; DepMap 19Q4; md5 `998fb61f79c81ac0558fb99d84841dc7`);
- **CCLE cell-line annotations**: `data/external/ccle/Cell_lines_annotations_20181226.txt` (measured doubling times, `Doubling.Time.Calculated.hrs`; Broad Institute CCLE portal; md5 `4135a80259211b6cbb2a405be8d3fc87`);
- **CTRPv2 PharmacoSet**: `PSet_CTRPv2.rds` on the external data disk (`$NETITH_DATA_DISK/data/PSet_CTRPv2.rds`; PharmacoDB/ORCESTRA PharmacoGx PharmacoSet; AAC and IC50; 887 cell lines, 544 compounds).

Registry `by_category` groups datasets by expected **storage location**, not current availability (`datasets[].exists` / `all_found` are authoritative; e.g. DrugComb is `local_external` but currently absent).

**Availability (registry scan 2026-12-24, reconciled against `/Volumes/Mac DS/data`):** 16/17 registered datasets are present. TCGA pan-cancer (`xena/tcgapancan/`), CTRPv2 (`PSet_CTRPv2.rds`), DepMap 26Q1 Chronos (`CRISPRGeneEffect.csv`), GSE131907 (`geo/GSE131907/`) and the 10x Visium/Xenium spatial input (`GraphHMM/processed/multi_cancer/BRCA_standardized.h5ad`) were verified on the external data disk. Only DrugComb v1.4 (`data/external/drugcomb/summary_table_v1.4.csv`) remains absent and `BLOCKED_DATA_UNAVAILABLE` in `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`; no simulated/imputed values may replace it. Obtain DrugComb from its public source listed above and below.

The exact file names, accessions, and download dates are recorded in
`results/submission/ENVIRONMENT.txt` and in the manuscript's Online Methods
(Data Provenance). Processed NetITH matrices are deposited on Zenodo
(DOI 10.5281/zenodo.25533767) and mirrored in `results/`.

## Data layout convention

Scripts locate external data via `NETITH_DATA_ROOT` (environment variable).
When it is unset, `scripts/netith_paths.py` checks candidate data roots in order
— `<repo>/data`, then mounted raw-data directories under `/Volumes/*/data` (for example `/Volumes/Mac DS/data`) — and uses the first that actually contains raw
inputs (GDSC IC50, TCGA Xena, CTRPv2, DepMap). Under a root, datasets are laid
out exactly as named in the table above (e.g. `gdsc_download/GDSC2_IC50_all.csv`,
`xena/...`, `geo/GSE131907/...`). If your data live elsewhere, set
`NETITH_DATA_ROOT=/path/to/data/root` — the layout below that root must match
the paths used in the scripts (see `scripts/02_controls/run_tf_activity_baseline.py`
for the simplest example). R scripts use the mount root instead
(`NETITH_DATA_DISK`, the directory that contains `data/`; auto-detected by
`code/R/00_global_config.R`).
