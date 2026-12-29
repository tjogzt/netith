# netith — Spectral entropy of transcription-factor networks

**Repository**: `github.com/tjogzt/netith`

**Journal submission package**: `results/submission/` (see `FINAL_SUBMISSION_CHECKLIST.md`; rebuilt 2026-12-22).

**Standardized GitHub release tree**: `submission/` (2026-12-23; numbered scripts, headers completed, package manifest; see `submission/README.md`). The working tree below is retained for provenance; `.checkpoint/` holds the pre-reorganization commit bundle and backup archive.

**Manuscript**: *NetITH, a transcription-factor network entropy score, shows lineage- and readout-dependent drug associations: a boundary characterization and provisional audit checklist* (Mo Q, Chen P, Xu C, Wang Y, Hu T, Sun Q, Zhu T; target: *Patterns* (Cell Press); submission in preparation).

NetITH is the von Neumann entropy of a sample-specific Laplacian built on a curated, signed CollecTRI TF→target graph with cohort-level expression weights. This repository contains the complete analysis pipeline: from public transcriptomic data to the manuscript's figures, tables, and every reported statistic.

## Primary analysis definition (adopted primary; chosen after inspecting the drug association — SI-N28)

All headline numbers use one canonical construction, defined in `results/master_results.yaml` under `primary_definition` and in the manuscript Methods ("Definition" and "NetITH Computation"):

| Choice | Primary definition | Sensitivity analyses (pre-specified menu, SI-N0) |
|---|---|---|
| Descriptor | NetITH_bulk — von Neumann entropy of the **non-normalized** graph Laplacian | Normalized Laplacian (SI-N18) |
| Network | CollecTRI signed TF→target prior, focused 239-gene set | Random 50% TF subsets, 800-TF set (SI-M1) |
| Edge weight | `A[tf,target] = w·\|z(tf)\|·\|z(target)\|`, `w ∈ {−1,+1}` | Activation-only variant (SI-N16) |
| z-score | Per-gene z-score within the reference cohort, **z-clip = ±3** | z-clip ±2, ±4, none (SI-N14) |
| Drug readout | GDSC **ln(IC50)**, 286 drugs | AUC readout (SI-N14) |
| Spatial/single-cell | NetITH_coexpr (`W = AAᵀ`), NetITH_cell, NetITH_E | Co-expression vs. w·\|z\|·\|z′\| (SI-M2) |

These choices were adopted as the primary definition after inspecting the drug association (SI-N28); the sensitivity menu in the right-hand column was fixed before the drug association was inspected (SI-N0) and every alternative construction is reported regardless of its result. Analyses added during review (independent PRISM re-estimation, the external SCENT comparator, the expanded audit-list calibration, and the construction-selection split-sample analysis) are post hoc and are labelled as such in the SI.

## What the paper shows

- NetITH is mathematically well defined, computable per sample, and orthogonal to genomic ITH (mutation burden, CNV entropy, methylation entropy).
- Its drug-sensitivity association (286/286 GDSC compounds directionally positive; 276 FDR<0.05) is robust to a degree-preserving network null model, an expression-dispersion (MAD) baseline, and purity/depth confounders — but the increment over simple baselines is modest (mean ΔR²=0.0019, median 0.0011).
- The association is **context-dependent**: inconclusive protective trends in TCGA survival, no neoadjuvant association under the fixed network, resistance-consistent in cell lines, null in PRISM and DrugComb validation (reported as negative results).
- Regulatory determinants learned in cell lines **attenuate in tumours** under the fixed network (*JUN*-only R² 0.28→0.126; median 0.173 across 33 TCGA cancer types).
- The paper distills a four-test reporting protocol (null model, scalar baseline, confounding check, fixed-network cross-platform recomputation) for network-state descriptors.

## Repository layout

```
├── code/R/           R analysis chain (00–16, 19–23, sequentially numbered) + run_all.R
│   └── figures/      All 19 manuscript figures (Fig 1–4, Fig S1–S16)
├── scripts/
│   ├── 00_data/          Data preparation (expression preprocessing; download script)
│   ├── 01_core/          NetITH computation and primary analyses (GDSC, TCGA, meta-analysis, calibration)
│   ├── 02_controls/      Construct controls and audits (null model, MAD, purity/depth, permutation,
│   │                     TF-activity baselines, 50% TF subsets, PRISM, DepMap version audit, benchmarks)
│   ├── 03_drugs_ner/     Drug sensitivity, CRISPR dependency, NER hypothesis generation, DrugComb validation
│   ├── 04_singlecell/    Single-cell validation (GSE131907, co-expression formulation, EMT/stemness/DTP)
│   ├── 05_replications/  Independent cohort replications (GSE120575, GSE72056, GSE123139, GSE115978, Xue2022)
│   ├── 06_spatial/       Spatial transcriptomics (Visium, Xenium, multi-cancer; incl. visualisation)
│   ├── 07_clinical/      Clinical analyses (GSE25066 neoadjuvant, IMvigor210, DCA, nomogram, panel feasibility)
│   ├── 08_tests/         Automated consistency checks and regression tests
│   └── archive/          Exploratory/legacy scripts retained locally; not part of the published pipeline
├── src/              Shared library (network_entropy, grn_inference, benchmarking, visualization)
├── tests/            Unit tests
├── release/          Curated GitHub release tree (see release/README.md)
└── results/          Analysis outputs; results/submission/ = journal submission package
```

`code/R/run_all.R` runs the full chain (R analyses + replication scripts + all figures);
`scripts/08_tests/verify_consistency.py` runs 32 automated data-integrity checks against the archived submission artifacts (`results/submission/source_data/`, `results/submission/tables/`).

R analysis chain: 22 numbered scripts (00–16, 19–23) + 19 figure scripts; Python scripts under scripts/: 106 (non-archive)
(each = one manuscript analysis); exploratory/legacy scripts are kept in `scripts/archive/` and are not
part of the published pipeline.

## Environment

```bash
conda env create -f environment.yml
conda activate netentropy
```

Tested with Python 3.12 (see `results/submission/ENVIRONMENT.txt` for the exact package versions used in the final analysis run).

Canonical score in Python: `from src.network_entropy.netith import netith_bulk_entropy` — it validates a square matrix, symmetrises `A + A.T`, and fixes the non-normalised Laplacian (`normalize_laplacian=False`). The lower-level `von_neumann_entropy()` keeps its standard normalised-Laplacian default; do not use it directly for the NetITH construction.

## Data

All primary data are public from their source consortia (accessions listed in the manuscript's Experimental procedures, Resource availability):

| Dataset | Source | Used for |
|---|---|---|
| GDSC2 | GDSC portal (expression, IC50) | Bulk NetITH, drug sensitivity (286 drugs) |
| TCGA pan-cancer | Xena (EB++AdjustPANCAN RNA-seq), GDC (MC3 v0.2.8) | Survival, calibration, mutation orthogonality |
| DepMap 26Q1 | DepMap portal (Chronos gene effect) | CRISPR differential dependency |
| DrugComb v1.4 | Zenodo 10.5281/zenodo.11102665 | NER-5 external concordance |
| GSE25066 / GSE131907 | GEO | Neoadjuvant pCR validation; single-cell |
| IMvigor210 | NCT02108652 companion data | Immunotherapy validation |
| CollecTRI | data/collectri_network.csv (snapshot in this repo) | Curated TF→target prior |
| 10x Visium / Xenium | Public 10x datasets | Spatial transcriptomics |

Large raw matrices are **not** redistributed in this repository; `data/README.md` documents how to obtain them. The CollecTRI snapshot (`data/collectri_network.csv`) and the processed NetITH matrices (Zenodo deposit, DOI 10.5281/zenodo.25533767) are versioned with checksums.

**Data path resolution.** Python scripts import `scripts/netith_paths.py`, which resolves `REPO_ROOT` relative to the script (`data/collectri_network.csv` anchor) and `DATA_ROOT` from `NETITH_DATA_ROOT` if set, otherwise the first mounted `data/` directory that contains raw inputs (e.g. `/Volumes/Mac DS/data`, or any `/Volumes/*/data` volume with the expected raw inputs), else `<repo>/data`. R scripts use `NETITH_DATA_DISK` — the mount root that contains `data/` — and `code/R/00_global_config.R` auto-detects `/Volumes/Mac DS` and other `/Volumes/*` mounts when the variable is unset. No absolute project path is baked into the code: the repository can be moved between disks.

## Pipeline order

1. `scripts/00_data/01_preprocess_data.py` — expression preprocessing (per-platform)
2. `scripts/01_core/run_gdsc_drug_sensitivity.py`, `run_tcga_validation.py` — bulk NetITH + primary associations
3. `scripts/02_controls/` — all construct controls (run in any order; each writes to `results/control/`)
4. `scripts/03_drugs_ner/` — drug/CRISPR/NER analyses
5. `scripts/04_singlecell/`, `scripts/05_replications/`, `scripts/06_spatial/`, `scripts/07_clinical/` — platform extensions and replications
6. `code/R/run_all.R` (figure scripts under `code/R/figures/`) — all manuscript figures (the former Python figure script `scripts/07_figures/generate_manuscript_figures_v2.py` is archived in `scripts/archive/`)
7. Revision analyses: `code/R/19_readout_panels.R` (CTRPv2/PRISM readout panels), `code/R/20_random_subnetwork_control.R` (random size-matched sub-network control), `code/R/21_tcga_continuous_meta.R` (per-SD TCGA meta-analysis), `code/R/22_doubling_time_adjustment.R` (doubling-time adjustment)
8. `python3 scripts/08_tests/verify_consistency.py` — 32 automated checks (must pass)

## Continuous integration

`.github/workflows/ci.yml` runs the unit test suite (`pytest tests/`) and the
32 automated consistency checks on every push and pull request.

## Reproducibility

A full-rerun verification (`results/submission/REPRODUCIBILITY_REPORT.md`) recomputed manuscript numbers from these scripts: 24 key results reproduced exactly and 18 legacy draft values corrected and traced to their analysis outputs. Separately, `scripts/08_tests/verify_consistency.py` runs 32 automated manuscript-to-source checks (32/32 pass). All analyses use fixed random seeds where applicable (seed=42).

## License

MIT — see [LICENSE](LICENSE).

## Citation

Mo Q, Chen P, Xu C, Wang Y, Hu T, Sun Q, Zhu T. NetITH, a transcription-factor network entropy score, shows lineage- and readout-dependent drug associations: a boundary characterization and provisional audit checklist. *Patterns* (Cell Press; submission in preparation). DOI to be added upon acceptance.
