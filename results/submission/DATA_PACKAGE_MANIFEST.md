# NetITH Submission Data Package Manifest

**Manuscript**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations (Draft v5.6, 2026-08-16)
**Target journal**: *Briefings in Bioinformatics* (Oxford University Press)
**Status**: Deposition-ready mapping. All files listed below exist under `results/` in the project repository `/Volumes/thinkplus/network/subject10`.

---

## 1. Main Figures (4; reorganized 2026-08-16 per review)

| Figure | Content | Source PDF |
|--------|---------|------------|
| Fig 1 | NetITH definition and GDSC/TCGA distributions | `results/figures/manuscript/Fig1_netith_definition_distribution.pdf` |
| Fig 2 | Drug response and clinical associations (RE labeled) | `results/figures/manuscript/Fig2_drug_response_clinical.pdf` |
| Fig 3 | Robustness, construct validity, cross-platform drivers | `results/figures/manuscript/Fig3_robustness_construct_validity.pdf` |
| Fig 4 | NER as hypothesis generation | `results/figures/manuscript/Fig4_ner_hypothesis_generation.pdf` |
| Supplementary Fig 1 | Spatial transcriptomics (single sections, hypothesis-generating) | `results/figures/manuscript/FigS1_spatial_transcriptomics.pdf` |
| Supplementary Fig. 16 | Calibration / DCA / nomogram (moved from main) | `results/figures/manuscript/FigS16_calibration_dca_nomogram.pdf` |

Regeneration: `python3 scripts/07_figures/generate_manuscript_figures_v2.py` (fail-fast, real data).

### 旧版主图（v2 取代，已删除）

| Figure | Content | Source PDF |
|--------|---------|------------|


## 2. Supplementary Figures (9: S3–S11)

| Figure | Content | Source PDF |
|--------|---------|------------|
| Supplementary Fig. 7 | DirectLiNGAM causal graph (14 TF-TF edges) | `results/figures/manuscript/FigS7_causal_graph.pdf` |
| Supplementary Fig. 8 | Genome-wide CRISPR-NetITH volcano | `results/figures/manuscript/FigS8_crispr_volcano.pdf` |
| Supplementary Fig. 9 | Proliferation mediation (Sobel, 200 drugs) | `results/figures/manuscript/FigS9_proliferation_mediation.pdf` |
| Supplementary Fig. 10 | Perturb-seq landscape + TF mediation + combinatorial screen | `results/figures/manuscript/FigS10_perturb_seq.pdf` |
| Supplementary Fig. 11 | Phospho-NetITH | `results/figures/manuscript/FigS11_phospho_netith.pdf` |
| Supplementary Fig. 12 | Teschendorff signaling-entropy benchmark | `results/figures/manuscript/FigS12_teschendorff_benchmark.pdf` |
| Supplementary Fig. 13 | EMT / stemness / DTP biological anchoring | `results/figures/manuscript/FigS13_emt_stemness_dtp.pdf` |
| Supplementary Fig. 14 | TCGA treatment-stratified survival (within-system validation) | `results/figures/manuscript/FigS14_treatment_stratified.pdf` |

## 3. Supplementary Tables (26: S1–S26) — File Mapping

| Table | Description (per manuscript) | Primary source file(s) |
|-------|------------------------------|------------------------|
| S1 | NetITH values, 1,420 GDSC cell lines | `results/gdsc/gdsc_netith_cell_lines.csv` |
| S2 | NetITH values, 8,384 TCGA samples | `results/tcga/tcga_netith.csv` |
| S3 | Drug sensitivity threshold analysis (286 drugs) | `results/depmap/netith_drug_thresholds.csv` |
| S4 | CRISPR differential dependency (18,530 genes) | `results/depmap/crispr_dependency_netith.csv`（`depmap_differential_dependency.csv` 已弃用，见 DATA_VERSION_NOTES D-7） |
| S5 | Drug combination predictions (154 combinations) | `results/depmap/drug_combination_predictions.csv` |
| S6 | DrugComb external validation (14 tested pairs) | `results/depmap/drug_combination_validation_summary.csv`; `..._detailed.csv` |
| S7 | GRN rewiring edge statistics (413 edges) | `results/depmap/network_rewiring_edges.csv`; `network_rewiring_tf_summary.csv`; `rewiring_edge_delta.csv`; `rewiring_consensus.csv` |
| S8 | Cross-cancer module conservation (32 cancers × 41 TFs) | `results/tcga/module_conservation_tf_coefs.csv`; `module_conservation_summary.csv` |
| S9 | Nomogram Cox model results (7 cancers) | `results/tcga/nomogram_cox_results.csv`; `nomogram_cindex.csv` |
| S10 | COSMIC gene association results (170 genes) | `results/gdsc/gdsc_mutation_netith.csv` |
| S11 | Virtual perturbation landscape (17,201 genes) | `results/depmap/perturbation/virtual_perturbation_genome_wide.csv`; `perturbation_effect_sizes.csv` |
| S12 | CRISPR-Expression convergence analysis | `results/depmap/perturbation/convergence.csv`; `results/depmap/activity_vs_expression_comparison.csv` |
| S13 | ITH benchmark comparison (6 metrics × 286 drugs) | `results/depmap/benchmark/*.csv` (see `BENCHMARK_SUMMARY.md`) |
| S14 | Teschendorff signaling entropy vs. NetITH (n=507) | `results/gdsc/teschendorff_benchmark_results.csv` |
| S15 | EMT / stemness / DTP biological anchoring | `results/depmap/emt_stemness_results.csv` |
| S16 | NER TF perturbation search (6,175 combinations) | `results/depmap/ner/ner2_tf_perturbation_search.csv` |
| S17 | NER drug sensitization ranking (286 drugs) | `results/depmap/ner/ner3_drug_sensitization.csv`; `ner4_entropy_reduction_index.csv` |
| S18 | Multi-cancer meta-analysis (26 cancers) | `results/tcga/multicancer_meta_analysis.csv` |
| S19 | Cross-platform calibration statistics | `results/depmap/crossplatform_calibration_stats.csv` |
| S20 | DCA net benefit summary (7 cancers) | `results/tcga/dca_summary.csv`; `dca_net_benefit.csv` |
| S21 | IMvigor210 multivariable logistic regression (n=298) | `results/imvigor210/imvigor210_netith_results.csv` |
| S22 | Instrumental variable analysis (top 50 drug-gene pairs) | `results/depmap/ext_d1_iv_analysis.csv` |
| S23 | Combinatorial TF interaction screening (190 pairs) | `results/depmap/ext_d5_combinatorial_screen.csv` |
| S24 | Phospho-NetITH drug comparison (286 drugs) | `results/depmap/ext_d6_drug_comparison.csv`; `ext_d6_phospho_netith.csv` |
| S25 | Co-expression formulation sensitivity analysis (113 patients) | `results/scrnaseq_validation/coexpr_formulation_patients.csv`; `coexpr_formulation_per_cancer.csv`; `coexpr_formulation_summary.json` |
| S26 | Within-system chemotherapy validation (GSE25066, 306 pCR-annotated) | `results/neoadjuvant/gse25066_netith_pcr.csv`; `gse25066_summary.json` |
| Supplementary Fig. 15 | Within-system neoadjuvant chemotherapy validation (GSE25066): forest plot, tertile pCR rates, distribution | `results/figures/manuscript/FigS15_neoadjuvant_pcr.pdf`; `results/figures/manuscript/FigS15_neoadjuvant_pcr.png`; `scripts/07_figures/generate_figS11_neoadjuvant.py` |

**New this revision**: treatment-stratified analysis files — `results/chemo_subset/tcga_treatment_classified.csv`, `results/chemo_subset/chemo_per_cancer_results.csv`, `results/chemo_subset/chemo_results.json` (JSON format needed by `scripts/07_figures/generate_manuscript_figures_v2.py`).

## 4. Deposition-Ready NetITH Value Matrices

| Matrix | Rows | File |
|--------|------|------|
| GDSC cell-line NetITH (S1) | 1,013 | `results/gdsc/gdsc_netith_cell_lines.csv` |
| TCGA tumor NetITH (S2) | 11,069 | `results/tcga/tcga_netith.csv` |
| Cross-platform calibrated NetITH | cell lines | `results/depmap/crossplatform_calibrated_netith.csv` |

These three files + the 24 table files above constitute the minimum reproducible data package.

## 5. Deposition Plan (C-1 / C-2)

- **GitHub** (code + tables): repository to be created from `/Volumes/thinkplus/network/subject10` (scripts/: 92 main pipeline scripts in 9 staged directories + archive of legacy scripts; results/tables-equivalent CSVs). MIT license. README draft with full code map: `results/submission/GITHUB_README.md`. → github.com/tjogzt/netith
- **Zenodo** (frozen data release): the 24 supplementary tables + NetITH value matrices + 12 figure PDFs, versioned with DOI. → [Zenodo DOI placeholder]
- **Large raw inputs** are public from their consortia (GDSC, TCGA via GDC, DepMap 26Q1, DrugComb, IMvigor210, GSE131907, 10x Visium/Xenium datasets); no re-hosting of raw files planned.
- DOIs to be inserted into the manuscript Methods ("Code and Data Availability") and cover letter upon release.

## 6. Pre-Submission Remaining Actions

- [x] Create GitHub repository and push code (82 scripts + manifest) — https://github.com/tjogzt/netith
- [ ] Generate Zenodo deposition; obtain DOI
- [ ] Fill author list, affiliations, ORCIDs, and corresponding-author details (manuscript + cover letter placeholders)
- [ ] Confirm suggested-reviewer contact details and conflict-of-interest statements
- [ ] Final pass on figure resolution (journal requires ≥300 dpi raster / vector PDFs — all PDFs vector by construction)
- [ ] Verify title/subtitle character counts against journal limits (title ≈ 110 characters main + subtitle 80)

*Generated: 2026-08-14 | Consistent with MANUSCRIPT_DRAFT.md v5.1 and COVER_LETTER.md (2026-08-14)*

---

## 7. Submission-Ready Copies (results/submission/, assembled 2026-08-16)

| Directory | Content | Count |
|-----------|---------|-------|
| `results/submission/figures/` | Main Fig1–4 + Supplementary Fig. 7–10 + Supplementary Fig1–3, vector PDF + 300-dpi PNG each | 34 files |
| `results/submission/tables/` | Supplementary Tables S1–S26 data files, prefixed `Supplementary_Table_NN_` | 44 files |
| `results/submission/source_data/` | Figure source data (all CSV/JSON inputs of `scripts/07_figures/generate_manuscript_figures_v2.py`, flattened with `__` path separators) — satisfies Nature Portfolio figure source-data policy | 31 files |
| `results/submission/MANUSCRIPT_DRAFT.md`, `.docx`, `.tex`, `.pdf` | Main manuscript (v5.7) | 4 files |
| `results/submission/Supplementary_Information.md`, `.tex`, `.pdf` | Supplementary Information | 3 files |
| `results/submission/Cover_Letter.tex`, `.pdf` | Cover letter | 2 files |

Assembly log: `results/submission/ASSET_PREPARATION_LOG.txt`.

## 8. Reproducibility evidence

| Item | Path |
|------|------|
| Full-rerun verification report (24 reproduced + 18 corrected orphan figures; every manuscript number traceable to a script + output) | `REPRODUCIBILITY_REPORT.md` |
| Rerun output: DepMap 26Q1 differential dependency (authoritative) | `results/depmap/depmap_differential_dependency.csv` |
| Rerun output: control analyses (null model / MAD / purity-depth / TF activity / mediation bootstrap / nomogram bootstrap / 26Q1 audit) | `results/control/*` |
| Rerun output: single-cell co-expression + compendium | `results/scrnaseq_validation/*` |
| Rerun output: Xenium 30k-sample per-cell NetITH | `results/depmap/spatial_xenium_netith.csv` |
| Rerun output: spatial Visium per-spot NetITH | `results/depmap/spatial_visium_netith.csv` |

## 9. Editorial-required documents

| Item | Path |
|------|------|
| Reporting Summary (draft, author to finalise against the submission-system form) | `REPORTING_SUMMARY.md` |
