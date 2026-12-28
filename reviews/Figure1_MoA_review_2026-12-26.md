# Figure 1 — MoA review (2026-12-26)

- **Object**: `results/figure_review/FigureReviewAtlas.pdf` p.2 (Figure 1), source `submission/figures/Fig1_netith_definition_distribution.pdf`, manuscript legend `results/MANUSCRIPT_DRAFT.md` §Figure legends, Atlas review map.
- **MoA route**: `moa-mode` → `max` preset; 5 reference seats attempted, 1 failed (`qwen3.8-max-prime`, IncompleteRead), **4/5 substantive returns**; aggregator `grok-4.7`.
- **Reference consensus**: **NEEDS_REVISION (4/4)** — labels/legends/statistical annotation only; no data change, no recalculation, no source recolour, no new panel.
- **Chair fact-check added after the round**: verified TCGA sample counts and TCGA sample-type definition. These convert two “verify” items into confirmed caption defects.

## Verified facts (chair)

- `results/tcga/tcga_netith.csv`: 11,069 rows = 9,702 code `01` + 737 code `11` + 630 other (`06` 395, `03` 173, `02` 41, `05` 11, `.1` 9, `07` 1).
- 737 code-11 normals: 712 have a same-patient `01` tumour row; 25 do not.
- The 9 `.1` rows include 3 `-01.1` duplicate tumour rows and 6 `-02.1` recurrent-tumour rows; Panel C `endsWith("01")` excludes the 3 `-01.1` rows.
- TCGA sample-type definition: code 11 = **Solid Tissue Normal**; code 10 = Blood Derived Normal. The data have 737 code-11 and **0 code-10** rows. Therefore the current Figure 1C caption sentence “matched normals are predominantly blood-derived” is factually wrong.
- Source `code/R/figures/fig01_definition.R` uses `geom_histogram(bins = 60, after_stat(density))` for Panels B and C; it does **not** call `geom_density`. The Figure 1B legend currently says “Kernel density estimates”.

## Findings and recommended minimal edits

### P0 — Panel B label contradicts the 11,069 sample composition

**Visible text**: `TCGA (n=11,069 tumour + normal samples)`.

**Issue**: 630/11,069 (5.7%) are other sample types, and 9 `.1` rows are duplicate/other rows. The legend already says “primary tumours, matched normals and other sample types”; the panel label says only “tumour + normal”.

**Minimal edit**:
- Panel B label: `TCGA (n=11,069 samples; all sample types)`.
- Legend B: `TCGA n=11,069: 9,702 primary tumours (code 01), 737 solid-tissue normals (code 11), 630 other sample types (including 9 duplicate .1 rows)`.
- Do **not** drop the 630 rows or recompute medians; n and medians are correct.

### P0 — Figure 1C caption says “predominantly blood-derived”, but code 11 is Solid Tissue Normal

**Visible text**: `matched normals are predominantly blood-derived; this contrast tests sensitivity to sample type, not tumour-vs-normal biology`.

**Issue**: TCGA code 11 is Solid Tissue Normal; Blood Derived Normal is code 10. The table has 737 code-11 and no code-10 rows. The sentence is factually wrong.

**Minimal edit**: replace with `TCGA solid-tissue normal (code 11; n=737)` and delete the “blood-derived” claim. Do not substitute a code-10 claim unless the source data actually change.

### P1 — “matched normal” overstates the design; only 712/737 have a same-patient tumour

**Visible text**: `matched-normal (n=737)`; Panel C `normal (n=737)`; Atlas map `matched normal (n=737)`.

**Issue**: 712/737 have a same-patient `01` tumour row; 25 do not; the Mann–Whitney test is unpaired. “Matched normal” reads like a 737-pair matched design.

**Minimal edit**:
- Panel C label: `TCGA normal (code 11; n=737)`.
- Legend/Atlas: `TCGA primary tumour (code 01; n=9,702) vs TCGA normal (code 11; n=737); 712 normals have a same-patient tumour in this table, 25 do not; unpaired Mann–Whitney two-sided`.
- No paired reanalysis required for the current claim; if a paired sensitivity is desired, put it in SI, not this panel.

### P1 — Panel B legend calls histograms “kernel density estimates”

**Visible text**: legend B: `Kernel density estimates with medians labelled; n as indicated.`

**Issue**: source code uses 60-bin density histograms (`geom_histogram(bins=60, after_stat(density))`), not KDE.

**Minimal edit**: legend B `60-bin density histograms with medians labelled`; do not replot unless an actual KDE is wanted. Panel C legend can say `60-bin density histograms`.

### P1 — Panels B and C lack colour keys; C’s two distributions overlap almost completely

**Visible**: B and C use overlaid histograms and white label boxes with text only; no colour swatches or direct colour-coded labels. C tumour/normal medians differ by 0.01 and the histograms overlap almost entirely.

**Minimal edit**: in the existing label boxes, add small colour chips matching the histogram fill colours (B: GDSC/TCGA; C: tumour/normal). No new panel, no new legend box, no recolouring. Optional direct median labels at the distributions if space permits.

### P1 — Panel B needs an on-panel or first-line legend caution that GDSC/TCGA are not on a common absolute scale

**Issue**: B plots GDSC median 5.70 and TCGA 2.96 on one x-axis; NetITH is z-scored within each reference cohort and the manuscript explicitly says values are not directly comparable without calibration. Without a nearby caution, the panel can be read as “cell lines have more network entropy”.

**Minimal edit**: add to B legend first line: `NetITH is z-scored within each reference cohort; GDSC and TCGA magnitudes are not directly comparable.` If space permits, repeat as a short panel footnote. Do not add a calibration panel or change the axis.

### P1 — Panel D error-bar semantics are ambiguous

**Visible**: null bar `0.127 ± 0.031`; real bar `0.232` with no error bar; legend says bars mean, error bars SD across rewires; empirical p=0.001 and z=3.35 only in legend.

**Minimal edit**: label `0.127 ± 0.031 (SD across 1,000 rewires)`; state that `0.232` is the single observed curated network (hence no error bar); keep `empirical p=0.001` (and optionally `z=3.35`) in the legend or as a small annotation. Do not add a fabricated error bar to the real bar.

### P2 — Panel A schematic

No structural change required. Put clipping / trace-normalisation / negative-eigenvalue handling and the precise `λ̃` definition in the legend or Methods, not inside the schematic. Only add an arrow on the Laplacian→eigendecomposition wrap if visual inspection confirms it is ambiguous.

## Explicit CUT list

- Do **not** remove the 630 other sample types or recompute B/C/D to “clean” the comparison.
- Do **not** add a new calibration panel, paired sub-analysis panel, or new figure panel.
- Do **not** recolour source artwork; palette policy A is fixed (teal/vermilion chrome only).

## Propagation if accepted

1. Edit `code/R/figures/fig01_definition.R` labels/legend text and optional B/C colour chips; rerun Figure 1 source.
2. Copy the rebuilt Fig1 PDF/PNG to the four figure locations; update `FIGURE_MANIFEST.json` SHA and Atlas page.
3. Update `results/MANUSCRIPT_DRAFT.md` Figure 1 legend, replacing “Kernel density estimates”, “tumour + normal samples”, “matched normal”, and the blood-derived sentence.
4. Rebuild manuscript/SI PDFs and Atlas after the figure change; keep the change out of the frozen release unless a new release is explicitly issued.

*MoA review performed with 4/5 reference coverage; chair fact-checks added above.*
