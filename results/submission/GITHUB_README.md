# NetITH — Spectral entropy of transcription-factor networks

**Manuscript**: Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state (Tao Zhu; target: *Nature Computational Science*).

This repository contains the analysis code for the manuscript. Data inputs are public from their source consortia (see `MAPPING_TABLE.md` / `DATA_PACKAGE_MANIFEST.md` in the submission package); processed outputs are deposited on Zenodo (DOI placeholder) and mirrored in `results/`.

## Reproducibility

- Python 3.10+; pinned environment in `ENVIRONMENT.txt` (submission package).
- Full rerun verification: `REPRODUCIBILITY_REPORT.md` (24 numbers reproduced as published + 18 corrected).
- Automated consistency checks: `python3 scripts/08_tests/verify_consistency.py` (22 checks).
- Code Ocean capsule: to be created at submission (capsule link placeholder).

## Code Map

| Analysis | Script | Key outputs |
|---|---|---|
| Data preprocessing | `scripts/00_data/01_preprocess_data.py` | `results/intermediate/01_preprocessed.h5ad` |
| Bulk NetITH (GDSC/TCGA) | `scripts/01_core/run_gdsc_drug_sensitivity.py`, `scripts/01_core/run_tcga_validation.py` | `results/gdsc/gdsc_netith_cell_lines.csv`, `results/tcga/tcga_netith.csv` |
| Drug sensitivity | `scripts/01_core/run_gdsc_drug_sensitivity.py` | `results/gdsc/gdsc_drug_netith_correlations.csv` |
| Multi-cancer meta-analysis | `scripts/01_core/run_meta_analysis.py` | `results/tcga/multicancer_meta_analysis.csv` |
| CRISPR dependency | `scripts/03_drugs_ner/run_depmap_crispr.py`, `scripts/03_drugs_ner/run_crispr_dependency_netith.py` | `results/depmap/depmap_differential_dependency.csv` |
| Virtual perturbation | `scripts/03_drugs_ner/complete_perturbation_analysis.py` | `results/depmap/perturbation/virtual_perturbation_genome_wide.csv` |
| GRN ablation | `scripts/03_drugs_ner/run_crispr_causality.py` | `results/depmap/grn_ablation_results.csv` |
| NER pipeline | `scripts/03_drugs_ner/run_tf_combinatorial.py`, `scripts/03_drugs_ner/run_drugcomb_degree_permutation.py`, `scripts/03_drugs_ner/run_drugcomb_cellline_validation.py` | `results/depmap/drugcomb_degree_permutation/summary.json` |
| Cross-platform calibration | `scripts/01_core/run_crossplatform_calibration.py` | `results/depmap/crossplatform_calibration_stats.csv` |
| Single-cell | `scripts/04_singlecell/run_gse131907_validation_v3.py`, `scripts/04_singlecell/run_coexpr_formulation_validation.py` | `results/scrnaseq_validation/patient_netith.csv` |
| Spatial | `scripts/05_spatial/run_spatial_visium_netith.py`, `scripts/05_spatial/run_xenium_spatial_netith.py` | `results/` (per-platform outputs) |
| Nomogram/DCA | `scripts/06_clinical/run_dca_analysis.py`, `scripts/06_clinical/run_clinical_panel_optimization.py` | `results/tcga/nomogram_*.csv`, `results/tcga/dca_*.csv` |
| Controls (null model, MAD, purity/depth) | `scripts/02_controls/run_control_random_graph_null.py`, `scripts/02_controls/run_control_mad_purity.py`, `scripts/02_controls/run_control_depth.py` | `results/control/random_graph_null_summary.json`, `mad_purity_summary.json`, `depth_summary.json` |
| Figures | `scripts/07_figures/generate_manuscript_figures_v2.py` | `results/figures/manuscript/*` |
| Consistency checks | `scripts/08_tests/verify_consistency.py` | 22 automated checks |

## License

MIT.
