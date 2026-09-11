# Archive

Exploratory, legacy, and one-off scripts that are **not** part of the published
pipeline. They are retained for provenance and reproducibility of earlier
analysis stages. Not maintained; may reference superseded data versions,
old figure numbering, or pre-rerun (pre-eigvalsh-audit) code paths.

| Script | Status / replacement |
|---|---|
| `debug_*.py` | ad-hoc debugging helpers |
| `p0_*.py` | early P0 analyses, superseded by `scripts/01_core/run_p1_robustness.py` etc. |
| `run_coablation.py`, `run_depmap_lethality.py` | early dependency analyses |
| `run_drug_combinations.py`, `run_drugcomb_validation_v2.py` | superseded by `scripts/03_drugs_ner/run_drugcomb_*` |
| `run_full_pipeline.py`, `run_full_analysis.py`, `run_master_report.py` | monolithic orchestration, superseded by per-analysis scripts |
| `run_gse131907_validation.py` | superseded by `scripts/04_singlecell/run_gse131907_validation_v3.py` |
| `run_scrnaseq_netith_validation.py` | superseded by the v3 single-cell pipeline |
| `run_spatial_netith.py` | superseded by `scripts/05_spatial/run_spatial_visium_netith.py` / `run_xenium_spatial_netith.py` |
| `run_netith_dynamic_simulation.py` | exploratory simulation |
| `run_metabric_*.py`, `run_icgc_pcawg_validation.py` | exploratory external validation (not in manuscript) |
| `run_ner_strategy.py` | superseded by `scripts/03_drugs_ner/run_tf_combinatorial.py` |
| `run_collectri_pipeline.py` | superseded by `scripts/01_core/run_gdsc_drug_sensitivity.py` |
| `run_crispr_perturbation_landscape.py` | superseded by `scripts/03_drugs_ner/complete_perturbation_analysis.py` |
| `ext_d3_proliferation_mediation.py` | superseded by `scripts/02_controls/run_mediation_bootstrap.py` |
| `generate_manuscript_figures.py`, `figures_perturbation.py`, `generate_figS14_sample_flow.py` | superseded by `scripts/07_figures/` |
| `extract_key_numbers.py`, `run_extended_validation_report.py` | one-off audit/report tools |

| `run_tf_activity_baseline_ext.py` | merged into `scripts/02_controls/run_tf_activity_baseline.py` (L7 extension block) |
| `run_depmap_26q1_audit.py` | superseded by `scripts/02_controls/run_depmap_26q1_differential.py` |
| `00_scan_existing_data.py`, `02_run_pyscenic.py` | one-off data discovery / pySCENIC experiments (not in manuscript) |
| `run_gdsc_multiomics.py` | exploratory multi-omics (GDSC CNV ρ≈0.11 retained via `run_gdsc_mutations.py`/truth table) |
| `run_generalized_entropy.py`, `run_network_dissection.py` | exploratory entropy variants, not in manuscript |
| `run_tcga_jun_validation.py` | superseded by `scripts/01_core/run_crossplatform.py` |
| `run_tf_activity_netith.py`, `run_netith_ml_predictor.py`, `run_netith_threshold.py`-era analyses | exploratory |
| `benchmark_genomic_ith.py`, `benchmark_pancancer_cv.py` | superseded by `scripts/02_controls/run_ith_benchmark.py` |
| `run_multicancer_validation.py` | superseded by `scripts/01_core/run_tcga_validation.py` + `run_meta_analysis.py` |
| `run_*` exploratory drug/immune/spatial/clinical scripts | exploratory analyses not used in the manuscript |
