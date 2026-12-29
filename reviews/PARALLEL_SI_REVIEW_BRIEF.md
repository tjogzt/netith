# Parallel SI figure review brief

Project root: `/Volumes/Mac DS/subject10` (branch `a1-identity-and-config-2026-12-24`). Work only inside this root. Figures 1–3 are already reviewed and fixed; do NOT modify them, their scripts, or their captions.

## Task for each assigned Figure Sx

1. Load the `cns-figure-skill` via `skill_view(name='cns-figure-skill')` and follow its review rubric. Use the skill's `audit_pdf_print()` and `check_legend_completeness()` where applicable.
2. Review the current figure PDF in `results/submission/figures/` and its caption in `results/submission/Supplementary_Information.md` (also represented in `results/figure_review/FigureReviewAtlas.pdf`). Check for:
   - text collisions / clipping / line-through-text / unreadable labels;
   - legend >280 words, missing sample size/statistics/dispersion description, mismatches between caption and artwork;
   - typography/notation/palette consistency with the project style (Arial ≥8 pt, unified 青瓷-紫檀-藤黄-黛蓝 palette, `p = …`, `FDR < 0.05`, `R² = …`, `Cohen's d`, Unicode superscripts where appropriate);
   - factual/visual labels that contradict the caption.
3. Make only justified, minimal artwork fixes in the assigned figure source script. Regenerate the figure and copy its final PDF and PNG into `results/submission/figures/`.
4. Do NOT modify shared files: `results/MANUSCRIPT_DRAFT.md`, `results/submission/Supplementary_Information.md`, `results/figure_review/atlas_captions.json`, `build_review_atlas.py`, `results/figure_review/FIGURE_MANIFEST.json`, or any git state. Do NOT rebuild the Atlas. The parent will merge caption changes and rebuild the Atlas.
5. If the caption needs changes, write a proposed complete caption to `/Volumes/Mac DS/subject10/reviews/parallel_caption_updates/<ID>_caption.md` (for example `FigS4_caption.md`), with `title`, `body`, and the cns word count/warnings. Do not apply it to shared files.
6. Never invent data, numbers, or missing data sources. If a script cannot run because of missing data or an environment issue, report it precisely and do not fabricate output.
7. Use `Rscript` for R scripts; use `env -u PYTHONPATH /opt/anaconda3/bin/python3` for Python. `figS13_emt_stemness.R` needs `NETITH_DATA_ROOT="/Volumes/Mac DS/data"`. Other scripts may have their own data-root requirements; inspect the script.

## Assigned figure → script mapping

- `FigS1` → `code/R/figures/figS1_spatial.R`; source `FigS1_spatial_transcriptomics`
- `FigS2` → `code/R/figures/figS2_sample_flow.R`; source `FigS2_sample_flow`
- `FigS3` → `code/R/figures/figS3_tf_subset.R`; source `FigS3_tf_subset_50pct`
- `FigS4` → `code/R/figures/figS4_signed_vs_unsigned.R`; source `FigS4_signed_vs_unsigned`
- `FigS5` → `code/R/figures/figS5_sc_cohort_forest.R`; source `FigS5_sc_cohort_forest`
- `FigS6` → `code/R/figures/figS6_descriptor_census.R`; source `FigS6_descriptor_census`
- `FigS7` → `code/R/figures/figS7_causal_graph.R`; source `FigS7_causal_graph`
- `FigS8` → `code/R/figures/figS8_crispr_volcano.R`; source `FigS8_crispr_volcano`
- `FigS9` → `code/R/figures/figS9_proliferation_mediation.R`; source `FigS9_proliferation_mediation`
- `FigS10` → `code/R/figures/figS10_perturb_seq.R`; source `FigS10_perturb_seq`
- `FigS11` → `code/R/figures/figS11_phospho_netith.R`; source `FigS11_phospho_netith`
- `FigS12` → `code/R/figures/figS12_teschendorff.R`; source `FigS12_teschendorff_benchmark`
- `FigS13` → `code/R/figures/figS13_emt_stemness.R`; source `FigS13_emt_stemness_dtp`
- `FigS14` → `code/R/figures/figS14_chemo_subset.R`; source `FigS14_treatment_stratified`
- `FigS15` → `code/R/figures/figS15_calibration.R`; source `FigS15_calibration_dca_nomogram`
- `FigS16` → `scripts/P01_supplement/fig_S16_gwps_bulk_crossval.py`; source `FigS16_gwps_bulk_crossval`
- `FigS17` → `code/R/figures/figS17_tcga_original_forest.R`; source `FigS17_tcga_original_spec_forest`
- `FigS18` → `code/R/figures/fig04_ner_hypothesis.R`; source `Fig4_ner_hypothesis_generation` → submission name `FigS18_ner_hypothesis_generation`

## Required final report

For each assigned figure, report:
- verdict before/after;
- exact changes made;
- files changed;
- audit result (`ok`, text_collisions, line_through_text, type3 count);
- caption recommendation location and word count;
- unresolved issues, if any.
