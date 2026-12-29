# Devil's Advocate Report — NetITH manuscript (Patterns)

**Review date:** 2026-12-29  
**Seat:** Fixed Devil's Advocate (DA)  
**Manuscript:** *NetITH: transcription-factor network entropy with lineage-, readout- and panel-dependent drug associations and a provisional four-test audit list*  
**Materials read:** main text; SI notes SI-N0, SI-N3, SI-N18, SI-N21, SI-N26, SI-N28; SI Methods excerpts; Figure 1–4 legends; Table 1–4; `CITATION_AUDIT.md`; `TABLE_AUDIT.md`; `docs/SYNTHETIC_PROCEDURES.md`; `01_argument_chain.md`.  
**Not verified:** I did not re-run the code or independently recompute NetITH. Provenance/timing statements that exist only as retrospective SI narrative are marked not independently verifiable.

---

## 1. Strongest Counter-Argument

Read literally, the paper's declared main contribution — the four-test audit list — is refuted by the manuscript's own calibration. SI-N21 scores eleven gene-expression signatures, not network-state descriptors. Its results are: Test 2 specificity 0.57 (four of seven negatives pass, including random 20-gene sets); Test 3 specificity 0.2 in the original seven-member panel; the summed pass/fail score has AUROC 0.4 (worse than chance); and Test 4 sensitivity is 0.5 with an exact-binomial 95% lower bound of 0.10. Two of the four "tests" are explicitly "diagnostic (no validated gate)." A checklist that does not discriminate its own controls, and is calibrated on a different class of object, is a proposal, not a validated methodological contribution. Meanwhile the headline negative result is a statement about an outcome-chosen estimator: the non-normalized Laplacian was adopted because it gave ρ = +0.232, whereas the mathematically standard normalized Laplacian gives ρ = −0.124 (4/286 positive); the primary ±3 construction was selected in 0/200 honest split-sample selections, and "selection-adjusted p = 0.002" is a label-permutation p, not a selection-bias correction. Because the score's sign and magnitude change with arbitrary normalization choices, the paper establishes neither a well-defined stable quantity nor a general boundary for network-state descriptors. At most it is a careful case study of one post hoc-selected score in one panel, with a reporting checklist attached.

---

## 2. Issue List

### CRITICAL

**DA-C1 — Headline audit-list contribution is unsupported by its own calibration (claim–evidence gap; instrument validity).**
- **Location:** Summary ms ll. 41–43; Results "Illustration and calibration of the audit list," ms ll. 475–494; Table 2; SI-N21 ll. 2366–2473.
- **Evidence:** The only calibration uses 4 literature-positive gene-expression signatures (proliferation, ER, immune-cytolytic, HER2) and 7 negatives (lineage/random gene sets), not network-state descriptors. In the expanded 11-member panel: Test 4 sensitivity 0.5, specificity 1.0; Test 2 specificity 0.57 among negatives; exact-binomial 95% lower bound on sensitivity 0.10. In the original seven-member panel: Test 3 specificity 0.2; summed pass/fail ROC AUC 0.4 (the expanded run did not re-expand Test 3). Test 2 and Test 4 have "no validated gate." SI-N21 itself says this calibration "illustrates direction detection rather than frozen-parameter transfer," i.e., it is not even the Test 4 operation defined in Table 2.
- **Why it matters:** The title, Bigger Picture, Highlights, and Summary name the audit list as the principal methodological output. A checklist whose only calibration is non-discriminating, non-specific, and off-target (gene signatures, not network-state scores) cannot support that claim. "Provisional" does not supply the missing validity evidence.
- **Proposed fix:** Reframe as a proposed reporting checklist with no validated-instrument claim; remove "audit list" from the title/highlights or restrict it to "proposed checklist." Report the full per-test 2×2 calibration (including Test 2/3 specificity). Validate on ≥2 independent network-state descriptors across ≥2 arenas with pre-specified gates; otherwise withdraw the claim.

**DA-C2 — Summary's "survives split-sample selection across z-clip, sign-handling and normalization variants" is contradicted by the data (claim drift / robustness overstatement).**
- **Location:** Summary ms ll. 38–40; Construction-selection sensitivity ms ll. 156–169; Table 4; SI-N0 ll. 786–800; SI-N28 ll. 3078–3102.
- **Evidence:** SI-N28 reports that the selection procedure chose the unclipped signed construction in 99% of splits and ±4 in 1%; **no split selected the primary ±3 construction** and **no split selected the normalized construction**. Full-data normalized association is ρ = −0.124, 4/286 positive. The p = 0.002 is a label-permutation null (100 permutations × 5 splits), which tests whether drug labels are exchangeable, not whether the reported primary survives selection across normalization variants. SI-N0 also states "none of the alternatives changes the main conclusions: (i) normalized Laplacian" — false for the drug association, which becomes null.
- **Why it matters:** A reader will infer that the headline association is robust to normalization. It is robust only conditional on selecting the non-normalized variant after seeing the outcome: the primary was never the honest selection winner, and the honest winner (unclipped) has ρ = 0.259. The "selection-adjusted" language overstates what was computed.
- **Proposed fix:** Rewrite Summary: the association is conditional on choosing the non-normalized Laplacian; the normalized variant is null and the ±3 primary was selected in 0/200 splits; the best-of-six procedure selects the unclipped construction 99% of the time (ρ ≈ 0.258–0.259). Describe p = 0.002 as a permutation test of the selected construction's drug-label association, not a selection-bias correction. Correct SI-N0.

**DA-C3 — The "well-defined, stable graph-spectral quantity" claim is undermined by the actual construction and its outcome-driven choice (construct validity / definition).**
- **Location:** Definition ms ll. 88–110; question (i) ms ll. 75–77; SI-N18 ll. 2007–2069; Table 4.
- **Evidence:** (i) Main text says "the spectrum is trace-normalised"; the implementation normalizes by the **unclipped** trace after negative eigenvalues are clipped, so the spectrum sums to 1 + ε, with ε = 0 in 80.3% of GDSC samples but median 1.97% and maximum **18.26%** among the 19.7% affected. The main text does not disclose this. (ii) The normalized Laplacian flips the association to −0.124 (4/286 positive). (iii) A fully renormalized variant shifts H by median +0.11 bits (Spearman 0.70 between variants) and reduces the drug association from 0.232 to 0.157. (iv) The authors chose the non-normalized, unclipped-trace form because it is "decisively" the one carrying the drug association and "stronger but mathematically approximate" (SI-N18). 
- **Why it matters:** The paper's answer to question (i) and its conclusion ("a well-defined network-state descriptor") are not supported: the headline quantity is one of several arbitrary near-normalizations selected to maximize the outcome association, and its sign is not stable. The negative boundary claim therefore applies to a selected estimator, not to "NetITH" as a definition or to network-state entropy generally.
- **Proposed fix:** Specify a mathematically proper spectral functional a priori (e.g., positive-semidefinite transform such as |λ| or λ², with renormalization), report it alongside the selected variant, and use the proper construction for inferential claims. Align the main-text definition with the code; disclose ε distribution and clipping in the main text. Remove "well-defined/stable" unless derived independently.

### MAJOR

**DA-M1 — Selective reporting of calibration performance (cherry-picking).**
- **Location:** Results ms ll. 482–490 (main text reports only Test 4 sensitivity 0.5/specificity 1.0) vs SI-N21 ll. 993–1000 (Test 2 specificity 0.57; Test 3 specificity 0.2; original Test 3 specificity 0.2). The main text does disclose AUROC 0.4 for the 7-member panel, but not the per-test false-positive rates.
- **Why it matters:** The main text's selective sensitivity/specificity pair makes Test 4 look like a validated gate, while the in-system tests accept most negatives. This is material to the audit-list claim.
- **Proposed fix:** Report a table of sensitivity/specificity for each test in each calibration panel; include the failures in the main text; state explicitly which tests have no validated gate.

**DA-M2 — "Directional uniformity" is claimed as a differentiator while the paper's own null refutes it (internal contradiction).**
- **Location:** Construct Controls ms ll. 126–128 ("null networks average 281/286 (98.3%) directionally positive and 8% reach 286/286 … the discriminating quantity is association strength, not direction") vs Results ms ll. 289–291 ("differentiator was directional uniformity"), Limitations ms ll. 420–422 ("carries directional uniformity (286/286)"), and Table 2 Test 2 ("higher directional consistency").
- **Why it matters:** Directional consistency was the only remaining claimed advantage over scalar baselines once association strength failed to beat MAD (0.232 vs 0.274). If null networks are 98.3% positive and 8% reach 286/286, 286/286 is not discriminative and cannot justify the network construction or the audit-list framing.
- **Proposed fix:** Either remove directional uniformity as a differentiator or quantify it against the null (e.g., 8% of null networks reach 286/286) and report the null-relative excess. Rewrite all three passages consistently.

**DA-M3 — N = 1 descriptor and N = 1 arena do not support a general audit list for "any network-state descriptor" (overgeneralization).**
- **Location:** Bigger Picture ms ll. 20–26; Introduction ms ll. 72–79; Discussion ms ll. 437–465; Data-science maturity ms ll. 44–48; Conclusion ms ll. 501–507.
- **Evidence:** The audit list is applied only to NetITH; the calibration uses gene-expression signatures, not other network-state descriptors; no second arena is tested; Data-science maturity concedes it "has not been validated across domains." Yet the text says the list is "for evaluating any network-state descriptor before cross-system use."
- **Why it matters:** A single-score case study cannot establish a general reporting standard. The claim is broader than the evidence and is the main basis for novelty.
- **Proposed fix:** Recast as a case study plus a candidate checklist. If a general claim is retained, validate on ≥2 established network-state descriptors (e.g., signaling entropy, differential network entropy) in ≥2 arenas with pre-specified thresholds.

**DA-M4 — Multiple, unreconciled scalar-baseline and null-model definitions (numbers/definition drift).**
- **Location:** main ms ll. 132–133 (focused-gene MAD: ρ 0.274, 264 vs 276 FDR<0.05, 270/286 directional) vs Fig. 3G legend ll. 981–982 ("expression MAD (benchmark definition) = 272/286; both 100% directional") vs ms ll. 289–290 ("census 800-gene MAD: 277 FDR calls; benchmark MAD definition: 272") vs SI-N3 l. 952 ("raw median ρ = 0.230 (277/286 FDR<0.05)") vs SI-N26 ll. 3003–3005 ("focused set … median drug ρ = 0.235 (286/286 positive)"). Null: directed configuration-model mean 0.127 (Fig. 1D, ms ll. 122–124) vs canonical census mean 0.140 (Table 2 Test 1; Discussion ms ll. 354–355).
- **Why it matters:** The reader cannot tell whether these are rounding, different gene sets, different cell-line intersections, or different implementations. The headline "same-gene baseline" comparison and the null p-values should be uniquely specified. Multiple definitions invite the appearance of post hoc baseline choice.
- **Proposed fix:** Add one table mapping each scalar baseline and null (gene set, definition, n, estimate, FDR count, direction); reconcile 0.230/0.232/0.235 and 276/277/286; explain why the null design changes between Fig. 1D and Table 2; designate the primary null and baseline and use them consistently.

**DA-M5 — Pre-specification/provenance is asserted but not independently auditable; SI-N0 contradicts itself.**
- **Location:** SI-N0 ll. 778–800; Table 3; Table 4; main ms ll. 67–70.
- **Evidence:** "The sensitivity menu … was fixed before the drug association was inspected" is a retrospective narrative with no protocol timestamp, registry, or independent record. SI-N0 simultaneously says "none of the alternatives changes the main conclusions," which is false for the normalized Laplacian. The primary construction is explicitly outcome-chosen, and the split-sample procedure cannot recover the full-data selection process.
- **Why it matters:** The paper's transparency claim is central; if pre-specification is only self-reported, the "pre-specified vs post hoc" distinction in Tables 3–4 is not auditable. This does not require misconduct — it requires evidence.
- **Proposed fix:** Archive a date-stamped protocol/analysis log (OSF or GitHub commit history with timestamps) and reference it; correct SI-N0; state plainly that provenance is self-reported and cannot be externally verified; consider reporting a fully pre-registered reanalysis on an independent panel.

### MINOR

**DA-m1 — Two dataset landing URLs fail automated checks.**
- **Location:** References 31 (GDSC, HTTP 410) and 45 (PharmacoDB, HTTP 503), per `CITATION_AUDIT.md`; reference 47 points to the 10x landing page rather than specific datasets.
- **Fix:** Replace with stable dataset/portal URLs; add exact 10x dataset identifiers. This is a submission-readiness issue, not an analytic defect.

**DA-m2 — Summary calls TCGA survival "construction-dependent" when the change is specification/estimand.**
- **Location:** Summary ms ll. 39–40 vs Results ms ll. 173–190.
- **Evidence:** Both the 20-cancer per-SD HR 1.029 and the 29-cancer per-unit HR 1.158 use the fixed 239-gene construction; what changes is per-SD vs per-unit coding and the event threshold. "Construction-dependent" is the wrong label here.
- **Fix:** Say "specification-dependent" or describe the two estimands explicitly; reserve "construction-dependent" for analyses that change the network/normalization.

**DA-m3 — "Recurs in a second panel" (CTRPv2) can be read as independent replication, but NetITH scores were carried over.**
- **Location:** Conclusion ms l. 503 vs Results ms ll. 228–231 and Limitations ms ll. 431–432 ("In every response panel NetITH was carried over by cell-line identity … readout-robustness checks rather than tests of the construction in an independent system").
- **Fix:** In the Conclusion and any Abstract-like text, call CTRPv2 a "second readout panel using carried-over GDSC scores"; avoid "recurs" without the qualifier.

**DA-m4 — Gene-set pre-specification is asserted but the focused set sits at the 96th percentile of random subnetworks.**
- **Location:** Limitations ms ll. 433–435; SI-N26 ll. 3003–3015.
- **Evidence:** Focused set median ρ = 0.232 (or 0.235) versus random size-matched subnetworks median 0.131 (range −0.055 to 0.311), 96th percentile, empirical p = 0.042. This is disclosed and is not necessarily improper, but the number of gene-set construction attempts and the exact rule timing should be documented; otherwise it reads as selection among many possible focused sets.
- **Fix:** Provide the full search/selection log for the 239-gene set and a timestamped protocol; report the percentile in the main text alongside the pre-specification claim.

---

## 3. Ignored Alternative Explanations / Paths

1. **Lineage/tissue-composition proxy, not network biology.** The paper's own within-lineage adjustment drops median partial ρ to 0.052 with 5/286 FDR<0.05 (ms ll. 207–210). The residual association could reflect imperfect lineage adjustment (25 cancer-type dummies do not capture continuous lineage programs, stromal/immune admixture, or differentiation state). A matched-lineage/isogenic design, deconvolution-adjusted analysis, or within-lineage drug-pair comparisons would test whether any network signal remains. The paper treats lineage as the explanation but does not exclude residual confounding by lineage subtleties.

2. **Weighted expression dispersion with a curated gene set; the graph is decorative.** Focused-gene MAD is stronger (0.274 vs 0.232), null networks are 98.3% directionally positive, and a signaling-entropy rate on the same CollecTRI scaffold reproduces ρ = 0.222 (ms ll. 145–148). This suggests the positive association may be a generic property of weighted expression magnitude on a curated TF–target set, not of spectral network topology. A graph-free statistic using the same 239-gene edge weights (e.g., mean/sum of w·|z|·|z′|, weighted dispersion, or a null that permutes gene labels on the same graph) would isolate whether eigenvalues add anything.

3. **Proliferation/growth-rate and readout artifact.** The ln(IC50) association weakens on CTRPv2 GR_AOC (ρ = 0.063; ms ll. 231–234) and lineage-adjusted readouts collapse; measured doubling time is only available for 399 lines and shows no correlation, but doubling time is a crude proliferation proxy. A proliferation expression program (or cell-cycle score) may mediate part of the association (SI-D1 reports only a minority). A primary growth-rate-corrected analysis in a panel with raw dose–response curves, and adjustment for a continuous proliferation metagene, would test whether the "resistance" association is a growth-rate/viability artifact.

4. **Technical/assay confounding.** NetITH is built from |z| products and a non-normalized Laplacian; it is sensitive to expression amplitude, dynamic range, and the number of detected genes. The paper tests a depth proxy (ρ = −0.114), five purity estimates, and batch-prone TCGA; it does not test library size, mean expression, or gene-detection rate directly, nor the effect of different normalization pipelines (e.g., TPM vs FPKM vs microarray vs RNA-seq). A negative-control analysis on permuted expression within sample or on random gene sets matched for expression level would help.

5. **Network-prior incompleteness/context specificity.** The CollecTRI prior is literature-curated, not tissue-specific; the sign flip with SCENT/STRING scaffolds and the weak correlation with the 800-TF formulation (ρ = 0.205) suggest the score's behavior is dominated by the scaffold and node set, not a stable regulatory quantity. Alternative: the association may reflect the prior's bias toward well-studied, proliferation-linked TFs (JUN/AP-1) rather than a general network-state property. A prior-agnostic random-graph or tissue-specific network comparison, and a pre-specified test on an independently curated prior, would address this.

6. **Statistical dependence/selection.** Drug correlations share a common axis (median |ρ| = 0.43; ≈19 effective tests), and construction choices were outcome-informed. The 286/286 direction and 276/286 FDR are not 286 independent successes. The paper acknowledges this, but the framing "all 286" and "276 FDR<0.05" in the Results can still overstate the evidence. A hierarchical model with a drug-class random effect, or a pre-registered confirmatory test in an untouched panel, would give a properly calibrated effect.

---

## 4. Missing Stakeholder Perspectives

- **Developers/defenders of network-entropy and signaling-entropy metrics.** The audit list is effectively applied to their class of methods, and the paper reimplements SCENT with a different scaffold and reports a sign reversal. Those authors were not involved; their view on implementation fidelity and fair benchmarking is missing. This is material to whether Test 4 and the census are fair.
- **Clinical trialists / translational oncologists.** The paper uses pCR, OS, and anti-PD-L1 response and discusses "cross-system use" and "clinical utility" (while disclaiming it). Clinical stakeholders should define what transferability would matter (e.g., uniformly treated cohorts, assay feasibility, decision-curve utility), and whether GSE25066 pCR is an appropriate test arena.
- **Biostatisticians / methodologists.** The pre-specification, selection-aware inference, and null-model design are the core of the paper's contribution; independent statistical review of the audit-list thresholds and the permutation procedure is absent. A prospective statistical analysis plan would be expected for a methods contribution.
- **Benchmark/data-resource community (GDSC, PRISM, CTRPv2, TCGA, DepMap).** Cross-screen disagreement and cell-line harmonization decisions (918-line intersection, readout variants) are resolved by the authors alone; data providers or benchmark curators could speak to the validity of cross-panel mapping and to known screen-specific artifacts.
- **Prospective users of the checklist (journal reviewers, benchmark developers).** No usability or reproducibility testing of the audit list by independent users, and no evidence that the checklist changes or improves evaluation of a network-state descriptor. This is the key missing validation stakeholder for the claimed methodological output.

---

## 5. Observations (Non-Defects)

- **Headline numbers are internally present and largely consistent with the tables/figures I checked:** 286 drugs; 276/286 FDR<0.05 in the main GDSC analysis; GDSC n = 1,013; TCGA n = 11,069 (9,702 primary tumours, 737 normals, 630 other); primary survival HR = 1.029 [0.987–1.072], p = 0.171; 239-gene focused network; 47 references; 30 numbered SI tables (all present, no duplicate/missing). The TCGA sample sum equals 11,069 and the reported HR matches Fig. 2A and the text.
- **The transparency architecture is unusually strong.** Outcome-chosen construction, the normalized-variant null, the near-normalized clipping approximation, and the failure of the expanded calibration are all disclosed somewhere in the manuscript/SI. The paper does not claim clinical utility or validated transfer. This candor is a genuine strength and should be preserved after reframing.
- **The negative claims that are best supported are appropriately narrow:** no single-gene reconstruction, no faithful cross-cohort coefficient transfer, no incremental predictive value beyond lineage/expression (mean ΔR² = 0.0019), and no independent prognostic value. These are consistent with the reported analyses.
- **The README/code/archive claims and citation audit are in good shape.** The citation audit found all 30 literature DOIs match Crossref, all GEO accessions verified, and only two dataset landing URLs needing fixes; the supplementary table audit found continuous numbering with no gaps.
- **The split-sample selection analysis (SI-N28) is a good-faith attempt** to quantify selection, even though its interpretation in the Summary overstates it. Keeping it in the paper, properly described, would strengthen the transparency claim.

---

## 6. Verdict on the Headline Contribution

**Yes — the CRITICAL findings invalidate the headline contribution as currently framed.** DA-C1 alone is sufficient: the four-test audit list, presented in the title, Bigger Picture, Highlights, and Summary as the principal methodological output, has no validating evidence — its only calibration uses non-network gene signatures and shows non-discrimination (AUROC 0.4), poor specificity (Test 2 0.57; Test 3 0.2), and sensitivity 0.5 with a 95% lower bound of 0.10. DA-C2 and DA-C3 independently undermine the robustness and "well-defined/stable" claims by showing that the primary construction was never selected in honest splits and that the normalized construction flips the sign.

**What remains:** a potentially useful, carefully executed negative case study of one outcome-chosen descriptor in one pharmacogenomic arena, plus a proposed checklist that has not been validated. The paper can be recast on that basis (retitle, remove "audit list" as a validated contribution, report the failed calibration fully, fix the Summary claims, reconcile the numeric variants). If the journal's acceptance criterion is a validated methodological contribution, the current manuscript does not meet it; if a transparent negative case study plus a candidate checklist is acceptable, the manuscript could be considered after major revision. As submitted, I recommend **reject or major revision with reframing**, not acceptance.
