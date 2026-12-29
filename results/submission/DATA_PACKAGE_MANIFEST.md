# NetITH Submission Data Package Manifest

**Manuscript**: NetITH, a transcription-factor network entropy score, shows lineage- and readout-dependent drug associations: a boundary characterization and provisional audit checklist
**Target journal**: *Patterns* (Cell Press)
**Status**: Deposition-ready mapping. All files listed below exist under `results/` in this project repository. Paths updated 2026-11-28 to the archived submission artifacts (`results/submission/source_data/`, `results/submission/tables/`) so the automated consistency check runs from a clean checkout.

---

## 1. Main Figures (3; NER moved to Supplementary Fig. 18)

| Figure | Content | Source PDF |
|--------|---------|------------|
| Fig 1 | NetITH definition and GDSC/TCGA distributions | `results/submission/figures/Fig1_netith_definition_distribution.pdf` |
| Fig 2 | Drug response and clinical associations (RE labeled) | `results/submission/figures/Fig2_drug_response_clinical.pdf` |
| Fig 3 | Robustness, construct validity, cross-platform drivers | `results/submission/figures/Fig3_robustness_construct_validity.pdf` |
| Supplementary Fig 1 | Spatial transcriptomics (single sections, hypothesis-generating) | `results/submission/figures/FigS1_spatial_transcriptomics.pdf` |
| Supplementary Fig. 15 | Calibration / DCA / nomogram (moved from main) | `results/submission/figures/FigS15_calibration_dca_nomogram.pdf` |
| Supplementary Fig. 16 | Guide-pseudobulk cross-validation of AP-1 CRISPRi (official K562 bulk file) | `results/submission/figures/FigS16_gwps_bulk_crossval.pdf` |
| Supplementary Fig. 18 | NER as hypothesis generation (moved from main Fig. 4) | `results/submission/figures/FigS18_ner_hypothesis_generation.pdf` |

Regeneration: `python3 scripts/07_figures/generate_manuscript_figures_v2.py` (fail-fast, real data).

### 旧版主图（v2 取代，已删除）

| Figure | Content | Source PDF |
|--------|---------|------------|


## 2. Supplementary Figures (9: S3–S11)

| Figure | Content | Source PDF |
|--------|---------|------------|
| Supplementary Fig. 7 | DirectLiNGAM causal graph (14 TF-TF edges) | `results/submission/figures/FigS7_causal_graph.pdf` |
| Supplementary Fig. 8 | Genome-wide CRISPR-NetITH volcano | `results/submission/figures/FigS8_crispr_volcano.pdf` |
| Supplementary Fig. 9 | Proliferation mediation (Sobel, 200 drugs) | `results/submission/figures/FigS9_proliferation_mediation.pdf` |
| Supplementary Fig. 10 | Perturb-seq landscape + TF mediation + combinatorial screen | `results/submission/figures/FigS10_perturb_seq.pdf` |
| Supplementary Fig. 11 | Phospho-NetITH | `results/submission/figures/FigS11_phospho_netith.pdf` |
| Supplementary Fig. 12 | Teschendorff signaling-entropy benchmark | `results/submission/figures/FigS12_teschendorff_benchmark.pdf` |
| Supplementary Fig. 13 | EMT / stemness / DTP biological anchoring | `results/submission/figures/FigS13_emt_stemness_dtp.pdf` |
| Supplementary Fig. 14 | TCGA treatment-stratified survival (within-system validation) | `results/submission/figures/FigS14_treatment_stratified.pdf` |

## 3. Supplementary Tables (S1–S32; S27 is a narrative inline table, S28–S32 are data files) — File Mapping

| Table | Description (per manuscript) | Primary source file(s) |
|-------|------------------------------|------------------------|
| S1 | NetITH values, 1,013 GDSC cell lines | `results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv` |
| S2 | NetITH values, 11,069 TCGA samples | `results/submission/tables/Supplementary_Table_02_tcga_netith.csv` |
| S3 | Drug sensitivity threshold analysis (286 drugs) | `results/submission/tables/Supplementary_Table_03_netith_drug_thresholds.csv` |
| S4 | CRISPR differential dependency (18,435 genes) | `results/submission/tables/Supplementary_Table_04_crispr_dependency_netith.csv`（`depmap_differential_dependency.csv` 已弃用，见 DATA_VERSION_NOTES D-7） |
| S5 | Drug combination predictions (154 combinations) | `results/submission/tables/Supplementary_Table_05_drug_combination_predictions.csv` |
| S6 | DrugComb external validation (14 tested pairs) | `results/submission/tables/Supplementary_Table_06_drug_combination_validation_summary.csv`; `results/submission/tables/Supplementary_Table_06_drug_combination_validation_detailed.csv` |
| S7 | GRN rewiring edge statistics (413 edges) | `results/submission/tables/Supplementary_Table_07_network_rewiring_edges.csv`; `results/submission/tables/Supplementary_Table_07_network_rewiring_tf_summary.csv`; `results/submission/tables/Supplementary_Table_07_rewiring_edge_delta.csv`; `results/submission/tables/Supplementary_Table_07_rewiring_consensus.csv` |
| S8 | Cross-cancer module conservation (32 cancers × 41 TFs) | `results/submission/tables/Supplementary_Table_08_module_conservation_tf_coefs.csv`; `results/submission/tables/Supplementary_Table_08_module_conservation_summary.csv` |
| S9 | Nomogram Cox model results (7 cancers) | `results/submission/tables/Supplementary_Table_09_nomogram_cox_results.csv`; `results/submission/tables/Supplementary_Table_09_nomogram_cindex.csv` |
| S10 | COSMIC gene association results (170 genes) | `results/submission/tables/Supplementary_Table_10_gdsc_mutation_netith.csv` |
| S11 | Virtual perturbation landscape (17,201 genes) | `results/submission/tables/Supplementary_Table_11_virtual_perturbation_genome_wide.csv`; `results/submission/tables/Supplementary_Table_11_perturbation_effect_sizes.csv` |
| S12 | CRISPR-Expression convergence analysis | `results/submission/tables/Supplementary_Table_12_convergence.csv`; `results/submission/tables/Supplementary_Table_12_activity_vs_expression_comparison.csv` |
| S13 | ITH benchmark comparison (6 metrics × 286 drugs) | `results/submission/tables/Supplementary_Table_13_gdsc_ith_benchmark_correlations.csv`; `results/submission/tables/Supplementary_Table_13_gdsc_ith_benchmark_summary.csv`; `results/submission/tables/Supplementary_Table_13_gdsc_ith_partial_correlations.csv`; `results/submission/tables/Supplementary_Table_13_tcga_ith_benchmark_samples.csv`; `results/submission/tables/Supplementary_Table_13_tcga_ith_benchmark_survival.csv` |
| S14 | Teschendorff signaling entropy vs. NetITH (n=507) | `results/submission/tables/Supplementary_Table_14_teschendorff_benchmark_results.csv` |
| S15 | EMT / stemness / DTP biological anchoring | `results/submission/tables/Supplementary_Table_15_emt_stemness_results.csv` |
| S16 | NER TF perturbation search (6,175 combinations) | `results/submission/tables/Supplementary_Table_16_ner2_tf_perturbation_search.csv` |
| S17 | NER drug sensitization ranking (286 drugs) | `results/submission/tables/Supplementary_Table_17_ner3_drug_sensitization.csv`; `results/submission/tables/Supplementary_Table_17_ner4_entropy_reduction_index.csv` |
| S18 | Multi-cancer meta-analysis (26 cancers) | `results/submission/tables/Supplementary_Table_18_multicancer_meta_analysis.csv` |
| S19 | Cross-platform calibration statistics | `results/submission/tables/Supplementary_Table_19_crossplatform_calibration_stats.csv` |
| S20 | DCA net benefit summary (7 cancers) | `results/submission/tables/Supplementary_Table_20_dca_summary.csv`; `results/submission/tables/Supplementary_Table_20_dca_net_benefit.csv` |
| S21 | IMvigor210 multivariable logistic regression (n=348; 298 with response annotation) | `results/submission/tables/Supplementary_Table_21_imvigor210_netith_results.csv` |
| S22 | Instrumental variable analysis (top 50 drug-gene pairs) | `results/submission/tables/Supplementary_Table_22_ext_d1_iv_analysis.csv` |
| S23 | Combinatorial TF interaction screening (190 pairs) | `results/submission/tables/Supplementary_Table_23_ext_d5_combinatorial_screen.csv` |
| S24 | Phospho-NetITH drug comparison (286 drugs) | `results/submission/tables/Supplementary_Table_24_ext_d6_drug_comparison.csv`; `results/submission/tables/Supplementary_Table_24_ext_d6_phospho_netith.csv` |
| S25 | Co-expression formulation sensitivity analysis (113 patients) | `results/submission/tables/Supplementary_Table_25_coexpr_formulation_patients.csv`; `results/submission/tables/Supplementary_Table_25_coexpr_formulation_per_cancer.csv`; `results/submission/tables/Supplementary_Table_25_coexpr_formulation_summary.json` |
| S26 | Within-system chemotherapy validation (GSE25066, 306 pCR-annotated; fixed-network NetITH_239 primary column, NetITH_reduced300 sensitivity column) | `results/submission/tables/Supplementary_Table_26_gse25066_netith_pcr.csv`; `results/submission/tables/Supplementary_Table_26_gse25066_summary.json` |
| S27 | NetITH construction variants (rendered inline in SI) | — |
| S28 | Construct-baseline comparison (null models, MAD, TF-activity, signaling entropy; median drug Spearman rho and directional consistency) | `results/submission/tables/Supplementary_Table_28_construct_baselines.csv` |
| S29 | Readout/panel robustness of the drug association (GDSC, CTRPv2, PRISM; raw and lineage-adjusted) | `results/submission/tables/Supplementary_Table_29_readout_panels.csv` |
| S30 | TCGA per-SD survival meta-analysis per-cancer estimates | `results/submission/tables/Supplementary_Table_30_tcga_per_sd_meta.csv` |
| S31 | Consolidated TCGA survival meta-analysis specifications | `results/submission/tables/Supplementary_Table_31_tcga_meta_archived.csv` |
| S32 | Merged provenance and construction-decision table | `results/submission/tables/Supplementary_Table_32_provenance_merged.csv` |
| (former Supp. Fig. 15) | Neoadjuvant GSE25066 panels consolidated into main Fig. 2C; script `code/R/figures/fig02_drug_response.R` |

**New this revision**: treatment-stratified analysis files — `results/submission/source_data/chemo_subset__chemo_results.json` (JSON format needed by `scripts/07_figures/generate_manuscript_figures_v2.py`); `results/chemo_subset/tcga_treatment_classified.csv` and `results/chemo_subset/chemo_per_cancer_results.csv` remain in `results/chemo_subset/`.

## 4. Deposition-Ready NetITH Value Matrices

| Matrix | Rows | File |
|--------|------|------|
| GDSC cell-line NetITH (S1) | 1,013 | `results/submission/source_data/gdsc__gdsc_netith_cell_lines.csv` |
| TCGA tumor NetITH (S2) | 11,069 | `results/submission/source_data/tcga__tcga_netith.csv` |
| Cross-platform calibration statistics | cell lines | `results/submission/source_data/depmap__crossplatform_calibration_stats.csv` |

These three files + the 24 table files above constitute the minimum reproducible data package.

## 5. Deposition Plan (C-1 / C-2)

- **GitHub** (code + tables): this repository (`scripts/`: 59 main pipeline scripts in 8 staged directories; `results/submission/tables/` CSVs). MIT license. README draft with full code map: `results/submission/GITHUB_README.md`. → github.com/tjogzt/netith
- **Zenodo** (frozen data release): the 24 supplementary tables + NetITH value matrices + 12 figure PDFs, versioned with DOI. → https://doi.org/10.5281/zenodo.25533767 (concept DOI 10.5281/zenodo.25533766)
- **Large raw inputs** are public from their consortia (GDSC, TCGA via GDC, DepMap 26Q1, DrugComb, IMvigor210, GSE131907, 10x Visium/Xenium datasets); no re-hosting of raw files planned.
- DOIs to be inserted into the manuscript Methods ("Code and Data Availability") and cover letter upon release.

## 6. Pre-Submission Remaining Actions

- [x] Create GitHub repository and push code (82 scripts + manifest) — https://github.com/tjogzt/netith
- [x] Generate Zenodo deposition; DOI 10.5281/zenodo.25533767 (published 2026-12-22; file netith-v5.8-2026-12-22.zip, 27,529,289 bytes, SHA-256 567699396272341587ff9d379f6a1ddd3672a8b9fd1e374e8b5a3e53c670c70d)
- [ ] Fill author list, affiliations, ORCIDs, and corresponding-author details (manuscript + cover letter placeholders)
- [ ] Confirm suggested-reviewer contact details and conflict-of-interest statements
- [ ] Final pass on figure resolution (journal requires ≥300 dpi raster / vector PDFs — all PDFs vector by construction)
- [ ] Verify title/subtitle character counts against journal limits (title ≈ 110 characters main + subtitle 80)

*Generated: 2026-08-14 | Consistent with MANUSCRIPT_DRAFT.md v5.1 and COVER_LETTER.md (2026-08-14)*

---

## 7. Submission-Ready Copies (results/submission/, assembled 2026-08-16)

| Directory | Content | Count |
|-----------|---------|-------|
| `results/submission/figures/` | Main Fig1–3 + Supplementary Fig. 1–18, vector PDF + 300-dpi PNG each | 42 files |
| `results/submission/tables/` | Supplementary Tables S1–S32 data files, prefixed `Supplementary_Table_NN_` | 49 files |
| `results/submission/source_data/` | Figure source data (all CSV/JSON inputs of `scripts/07_figures/generate_manuscript_figures_v2.py`, flattened with `__` path separators) — satisfies Nature Portfolio figure source-data policy | 31 files |
| `results/MANUSCRIPT_DRAFT.md`; `results/submission/MANUSCRIPT_DRAFT.docx`, `.tex`, `.pdf` | Main manuscript (v5.7) | 4 files |
| `results/submission/Supplementary_Information.md`, `.tex`, `.pdf` | Supplementary Information | 3 files |
| `results/submission/Cover_Letter.tex`, `.pdf` | Cover letter | 2 files |

Assembly log: `results/submission/ASSET_PREPARATION_LOG.txt`.

## 8. Reproducibility evidence

| Item | Path |
|------|------|
| Full-rerun verification report (24 reproduced + 18 corrected orphan figures; every manuscript number traceable to a script + output) | `REPRODUCIBILITY_REPORT.md` |
| Rerun output: DepMap 26Q1 differential dependency (authoritative) | `results/control/depmap_26q1_differential.csv` |
| Rerun output: control analyses (null model / MAD / purity-depth / TF activity / mediation bootstrap / nomogram bootstrap / 26Q1 audit) | `results/control/*` |
| Rerun output: single-cell co-expression + compendium | `results/submission/tables/Supplementary_Table_25_coexpr_formulation_patients.csv` |
| Rerun output: spatial Visium radial profile | `results/submission/source_data/depmap__spatial_visium_radial_profile.csv` |

## 9. Editorial-required documents

| Item | Path |
|------|------|
| Reporting Summary (draft, author to finalise against the submission-system form) | `REPORTING_SUMMARY.md` |

---

## Addendum 2026-12-06: review-response analyses

The following analyses were added during peer-review response and are part of the current
manuscript/SI. They are listed here so the data/code mapping remains complete.

| Analysis | Script | Outputs |
|---|---|---|
| Laplacian-normalization comparison (archived implementation) | `scripts/02_controls/run_laplacian_normalization.py` | `results/control/laplacian_scores.csv`, `laplacian_comparison_v2.json` |
| Construction-selection split-sample analysis, six candidates | `scripts/02_controls/run_construction_selection_splits_full_menu.py` | `results/control/construction_selection_*_full_menu.{csv,json}` |
| Reconstructability under a common five-fold CV | `scripts/02_controls/run_reconstructability_common_cv.py` | `results/control/reconstructability_common_cv.json` |
| Independent CCLE NP24 expression/response panel | `scripts/02_controls/run_ccle_independent_panel.py` | `results/control/ccle_independent_panel.{json}`, `ccle_independent_panel_drugs.csv` |
| Independent PRISM 19Q4 frozen-construction re-estimation | `scripts/02_controls/run_prism_independent_reevaluation.py` | `results/control/prism_independent_reevaluation.{json}`, `prism_independent_reevaluation_drugs.csv` |
| Matched-graph random-walk comparator | `scripts/02_controls/run_matched_graph_entropy.py` | `results/control/matched_graph_entropy.json` |
| Matched node/edge Teschendorff signaling-entropy comparator | `scripts/02_controls/run_matched_sr_teschendorff.py` | `results/control/matched_sr_teschendorff.json` |
| Expanded acceptance-direction calibration panel (11 members) | `scripts/02_controls/run_acceptance_calibration_expanded.py` | `results/control/acceptance_calibration_expanded/summary.json` |

External inputs for the independent PRISM and CCLE analyses are public (PRISM Repurposing 19Q4
secondary screen and CCLE/DepMap 18Q2 RNA-seq) and are not redistributed here; their provenance and
checksums are documented in SI-N19 and SI-N25.
