# Reviewer 3 Report

## Overall assessment

**Limits:** figures are not visible, so I assess legends only; I did not re-run analyses or check the code; OUP policy is not assessed; equation (1) is absent from the snapshot.

The manuscript is candid (negative findings are stated, not hidden) but for the journal's broad readership it does not yet work as a *descriptor characterization*. The problems are definitional and navigational, not honesty: NetITH is never operationalized (M1); the Results claim Fig. 1 establishes a "discriminating" score via a "positive control" that its own legend reports as p=0.41 (M2); the reusable protocol has no decision rules in the main text and Test-4 examples contradicting its definition (M3); and one name covers divergent statistics (M4). Only M1 blocks.

## Intended audience

Bioinformatics readers span computational biology, biostatistics, bioinformatics engineering and genomics. The text assumes graph-spectral theory (Laplacian, spectrum, trace normalisation), LiNGAM, and the CollecTRI/decoupleR ecosystem — the last GRN-specialist, the first two specialist. The Introduction does not calibrate.

## Strengths

- **Candour.** Readout specificity, the PRISM null, the AUC collapse and the GSE25066 reversal are reported; the admission that the non-normalised Laplacian was chosen after seeing the drug association — "a researcher degree of freedom we disclose here" — is exemplary.
- **The boundary table** (Table 2: system × direction × evidence) is the clearest entry point for a broad reader; it needs a title and earlier placement.
- **The SI is self-contained** where the main text is not (SI-N2, SI-N14); protocol self-testing and disclosure practices are strong.

## Major Concerns

### R3-M1 — Defined mathematically, never operationally (Blocking: Yes)

**Pointer:** "the von Neumann entropy of a sample-specific Laplacian on a curated CollecTRI TF–target graph (239 nodes) with cohort-level weights" (Abstract, Results). No sentence translates a high or low value into TF–target engagement.

**Concern:** NetITH is characterized by what it is *not* (not mutation burden, CNV or methylation entropy, not one gene, not purity) and by what it *predicts* (ln(IC50)), never by what it *measures*. "effective dimensionality" (Introduction) is undefined; "it captures regulatory-graph spectral dispersion rather than a plasticity pathway" (Discussion) restates the maths. Magnitudes go uninterpreted: "NetITH spans 5.05–6.73 (median 5.70) in GDSC … and 1.71–3.63 (median 2.96) in TCGA" (Results, "Basic properties") — a >2-bit shift for the same formula, treated only as a calibration nuisance. The Abstract's statistics compound this.

**Fix:** one plain-language paragraph, with an Abstract clause: what high/low NetITH implies biologically, a two-spectrum micro-example, and what a "bit" of H means — why TCGA sits so much lower. SI-D1's register is the model.

### R3-M2 — The opening claim contradicts the Fig. 1C legend

**Pointer:** "Fig. 1 summarizes … the tumour-versus-normal positive control … establishing at the outset that the score is computable, discriminating, and topology-sensitive" (Results, "A Regulatory-Network Entropy Score"). Fig. 1C: "median 2.95 vs 2.96; p=0.41 … NetITH does not separate the two sample types."

**Concern:** A "positive control" at p=0.41 cannot establish "discriminating"; the legend's own parenthetical ("this contrast tests sensitivity to sample type, not tumour-vs-normal biology") concedes this. A broad reader is told the score discriminates, then that it does not.

**Fix:** delete "positive control"/"discriminating"; describe Fig. 1C as a sample-type sensitivity check.

### R3-M3 — The four-test protocol is not reusable as written

**Pointer:** "each test with a pre-specified criterion" (Discussion, "A four-test reporting protocol"); Test 4: "recomputed on an independent system with the network held fixed".

**Concern:** (a) Tests 2–3 have no criteria in the main text ("must be evaluated against…", "must be orthogonal to…"); thresholds appear only in SI-N21 ("Test-3 purity criterion"). (b) Two competing nulls: Test 1's "canonical design: undirected double-edge swap … empirical p<0.05" conflicts with the Results' "directed configuration-model null … mean 0.127 … empirical p=0.001; z=3.35" and the protocol's 0.140/p=0.002 — two designs, p-resolutions 1/51 vs 1/1001, no guidance; SI-N20 calls the cross-row Test-1 comparison "qualitative". (c) Test-4 examples violate Test 4: "within GDSC, the drug association is ln(IC50)-specific and absent for AUC" is a readout change; "GSE25066 pCR OR 1.27→0.86 when the network was held fixed" is a construction change within one cohort — neither is an independent-system test. (d) Multiplicity is unspecified: "276 with FDR<0.05" alongside "≈19 effective independent tests". Finally, SI-N21 says in-system criteria "should not be interpreted as acceptance gates" while the Discussion calls all four "criteria".

**Fix:** a protocol table (estimand, null/design, statistic, threshold, multiplicity unit, gate vs diagnostic), one worked example per test, and relabel the AUC/GSE25066 items as sensitivity analyses.

### R3-M4 — "NetITH" denotes several statistics; headline counts aggregate them

**Pointer:** "We use an explicit nomenclature …: NetITH_bulk …, NetITH_coexpr …, NetITH_cell …, patient-level NetITH_E (Shannon entropy of the within-patient NetITH_cell distribution), and Phospho-NetITH" (Results, Definition — inside a 459-word paragraph).

**Concern:** The disclosure is correct but misplaced; downstream text uses "NetITH" unqualified: spatial "spot-level NetITH" is the co-expression variant, and the single-cell positive result "is carried by the Shannon-entropy formulation NetITH_E alone, whereas von-Neumann-entropy variants of the same per-cell distribution are null" (NetITH_E "near-orthogonal to the vN variants (Spearman ρ=−0.05)"). A sixth label, "NetITH_239", is unlisted. So the Abstract's "31,777 single cells" reads as one score when it is two datasets and ≥2 statistics. Node counts also shift (239 Abstract; 224/235/213 Methods), so "fixed network" means fixed *definition*.

**Fix:** reserve "NetITH" for the bulk construction, suffix all other uses, define labels at first use, add a construction/readout/result summary.

## Minor Comments

- **R3-m1 — Terms unglossed.** "a sample-specific signed Laplacian built from a curated CollecTRI TF–target prior and cohort-level expression weights" (Introduction): CollecTRI, Laplacian, degree-preserving null and trace normalisation need a gloss.
- **R3-m2 — Cell counts confuse.** "In 900 GSE131907 epithelial cells (…; 6,834 cells after QC…)" (Results, "Single-Cell and Spatial Resolution"): two unexplained counts in one clause.
- **R3-m3 — Terminology drift.** "network-state scores" (Abstract) vs "network-state descriptor" (Discussion); "entropy" serves the spectral quantity, Shannon entropy and loose usage.
- **R3-m4 — Abstract imprecision.** "11,069 tumour and matched-normal samples" vs Data Provenance ("9,702 primary tumours, 737 matched normals, remainder metastases/other"); and "fails a fixed-network transfer test" vs "an informational test rather than a dispositive rejection criterion" (Discussion).
- **R3-m5 — Legend gaps (legends only; legends are otherwise detailed and largely self-sufficient).** Fig. 3G is "Benchmark vs. 5 traditional ITH metrics" but reports two; Fig. 2B's "one cell line per point in the underlying correlation" does not describe a bar panel; the error-bar convention is stated only in SI Methods, while main legends differ (Fig. 1D SD vs Fig. 2A 95% CI).
- **R3-m6 — SI/navigation defects.** One image carries two legends (cross-cohort text under the Supplementary Fig. 4 image); an unfilled editorial comment cites a nonexistent "S16" (figures are S1–S15); Supplementary Table 27, the nomenclature table the main text depends on, sits outside the S1–S26 inventory; Table 28 duplicates Table 21; "(Table 2)" has no Table 1 or caption; SI-D2 says "three limitations" where the main text says "Four".
- **R3-m7 — Broken pointers.** "module definitions in SI-N10; Supplementary Fig. 10" (Results, "Hypothesis Generation") — Fig. 10 is the perturbation figure, NER is Fig. 4A. "normalized entropy H/log₂n … is reported … (Online Methods)": Methods describes only trace-normalised H.
- **R3-m8 — MAD baselines unlabelled.** "MAD-800: 277 FDR calls" (Results) vs "expression MAD (census, 800-gene)=272/286" (Fig. 3G), plus a focused-239 MAD (270/286; 264 FDR). The conflict touches the central "no raw-strength advantage" claim.
- **R3-m9 — Cover letter.** Helpful and candid for an editor from another subfield, with two risks: it omits that "sensitivity and specificity 1.0" rests on a two-member positive arm, and it lists "Main: 4 figures" while an uncaptioned table exists. Journal scope is editorial.

## Technical failings roll-up (only if technically grounded)

Text-consistency only; analyses not re-run, figures not seen.

1. **4-TF model R² conflict:** "R²=0.739" for the "GDSC 4-TF model (α selected by 5-fold CV)" (Online Methods NER-2; SI-N10) vs "in-sample Lasso R²=0.05, random-forest R²=0.71" (SI-N7; Fig. 3E).
2. **MAD-800 FDR count:** 277 (Results) vs 272 (Fig. 3G).
3. **Full-set median ρ:** 0.232 (Results, SI-N14) vs 0.235 (SI-M1, Fig. S3).
4. **Numbering/references:** duplicate Fig. S4 legend; stale editorial comment citing S16; Table 2 without Table 1; Table 28/21 duplication; H/log₂n pointer.
5. **Limitation count:** four (main text) vs "three" (SI-D2).

None changes the conclusions' direction, but a characterization paper should close them.

## Five-axis assessment (Originality / Scientific importance / Interdisciplinary readership / Technical soundness / Readability for nonspecialists)

- **Originality — Moderate.** Known pieces recombined; the contribution is the characterization discipline and protocol, and the authors concede "interpretability, not accuracy, is its contribution".
- **Scientific importance — Modest to moderate.** Useful field hygiene; ΔR²=0.0019, no PRISM transfer and no independent prognostic value cap the descriptor.
- **Interdisciplinary readership — Weak**; M1 and M4 bind, and one operational paragraph plus consistent labels would make it adequate.
- **Technical soundness — Appears careful** and self-critical; residual issues are reporting/consistency, not apparent analytic error — though analyses were not re-run and figures not seen.
- **Readability for nonspecialists — Weak** in the Abstract, Definition and first Results subsections (459- and 485-word paragraphs); better in the Discussion; the SI is comprehensive but needs m6's fixes.

## Recommendation posture (internal posture; not an editorial decision; no acceptance probability)

Internal posture: **major revision before the work can be assessed by the journal's general readership on its own terms.** Nothing impugns the study's honesty or direction; every concern is repairable in text; but the deliverable is a protocol others must reuse, so M1, M3 and M4 are load-bearing and M2 is a claim–data contradiction to correct. With the descriptor operationalized, the inventory usable and decision rules added, the candour and boundary table would be genuinely useful.
