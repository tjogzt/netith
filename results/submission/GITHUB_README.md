# NetITH — Spectral entropy of transcription-factor networks

**Manuscript**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations (Hu T, Mo Q, Chen P, Xu C, Wang Y, Sun Q, Zhu T; target: *Briefings in Bioinformatics* (Oxford)).

This repository contains the analysis code for the manuscript. Data inputs are public from their source consortia (see `MAPPING_TABLE.md` / `DATA_PACKAGE_MANIFEST.md` in the submission package); processed outputs are deposited on Zenodo (DOI placeholder) and mirrored in `results/`.

## Reproducibility

- Python 3.12 (tested); pinned environment in `environment.yml` and `ENVIRONMENT.txt` (submission package).
- Full rerun verification: `REPRODUCIBILITY_REPORT.md` (24 numbers reproduced as published + 18 corrected).
- Automated consistency checks: `python3 scripts/08_tests/verify_consistency.py` (23 checks).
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
| Expression permutation / TF-activity baselines | `scripts/02_controls/run_expression_permutation.py`, `run_tf_activity_baseline.py` | `results/control/expression_permutation.json`, `tf_activity_baseline*.json` |
| 50% TF-subset robustness | `scripts/02_controls/run_tf_subset_50pct.py` (+ `scripts/07_figures/generate_tf_subset_figure.py`) | `results/control/tf_subset_50pct_*` |
| PRISM secondary validation | `scripts/02_controls/run_prism_validation.py` | `results/control/prism_validation.json` |
| PRISM root-cause attribution (round-4) | `code/R/22_prism_root_cause.R` | `results/control/prism_root_cause.{json,md}`, `prism_root_cause_drugs.csv` |
| Amplitude-matched null / E2 (round-4) | `code/R/21_amplitude_equalized_null.R` | `results/control/amplitude_equalized_null.{json,md}`, `amplitude_equalized_null_drugs.csv` |
| Single-cell cross-cohort forest (FigS5) | `code/R/figures/figS5_sc_cohort_forest.R` | `results/figures/r/FigS5_sc_cohort_forest.{pdf,png}` |
| Four-test descriptor census (FigS6) | `code/R/figures/figS6_descriptor_census.R` | `results/figures/r/FigS6_descriptor_census.{pdf,png}` |
| R reimplementation (core + figures) | `code/R/02_netith_core.R` … `code/R/figures/fig*.R` | `results/figures/r/*` |
| Proliferation mediation / nomogram bootstrap | `scripts/02_controls/run_mediation_bootstrap.py`, `run_nomogram_bootstrap.py` | `results/control/mediation_bootstrap_*.csv`, `nomogram_bootstrap_summary.csv` |
| DepMap 26Q1 version audit | `scripts/02_controls/run_depmap_26q1_differential.py` | `results/control/depmap_26q1_differential.csv` |
| Single-cell pseudotime / GRN rewiring | `scripts/04_singlecell/run_gse131907_pseudotime.py`, `run_network_rewiring.py` | `results/depmap/gse131907_pseudotime_cells.csv`, `network_rewiring_edges.csv` |
| EMT / stemness / DTP anchoring | `scripts/04_singlecell/analyze_emt_stemness_dtp.py` | `results/depmap/emt_stemness_results.csv` |
| Neoadjuvant validation (GSE25066) / immunotherapy (IMvigor210) | `scripts/06_clinical/run_neoadjuvant_validation.py`, `scripts/01_core/run_imvigor210_validation.py` | `results/neoadjuvant/gse25066_netith_pcr.csv`, `results/imvigor210/` |
| ED figures (causal / perturbation / phospho) | `scripts/03_drugs_ner/ext_d1_causal_validation.py`, `ext_d5_perturb_seq.py`, `ext_d6_phospho_netith.py` | `results/depmap/ext_d*` |
| Figures | `scripts/07_figures/generate_manuscript_figures_v2.py` | `results/figures/manuscript/*` |
| Consistency checks | `scripts/08_tests/verify_consistency.py` | 23 automated checks |

## License

MIT.
