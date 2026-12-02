# Reviewer Report — Patterns (R2: originality / scientific importance)

**Manuscript:** "NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list" (`MANUSCRIPT_DRAFT.md`)

## 1. Overall assessment and recommendation posture

This is an unusually honest, meticulously documented audit of a per-sample spectral-entropy descriptor — but the descriptor itself is an incremental recombination of existing elements (CollecTRI prior + signed expression-weighted Laplacian + clipped von Neumann entropy), its only sustained positive finding is a drug-response association that is largely between-lineage, readout-specific, and no stronger than a trivial expression-dispersion baseline, and the proposed four-test audit list is a provisional checklist calibrated on seven members with two positives. The paper's genuine contribution is methodological hygiene rather than a methodological advance, and the biology, by the authors' own accounting, is a near-complete catalogue of nulls.

**Recommendation: Reject** — technically sound and unusually transparent, but neither the descriptor nor the audit list meets the *Patterns* bar of a "major methodological advance or ground-breaking insight" as currently framed.

## 2. Audience fit for *Patterns*

Partially suitable. *Patterns* explicitly seeks methodological advances and insights of broad cross-domain interest. The audit-list concept — a pre-flight checklist for any proposed network-state score — is squarely the kind of reusable methodological artifact the journal could publish, and the negative-result disclosure practices (estimand dual-tracking, researcher-degree-of-freedom disclosure, honest bounds) are exemplary and of interest to a broad data-science readership. However, the content is deeply pharmacogenomics-specific, the "method" is a checklist rather than an algorithm or analytical framework, and the single most novel scientific object (NetITH) is shown by the authors' own tests to add no predictive value over gene-expression MAD (mean ΔR²=0.0019). A reader outside cancer pharmacogenomics gains a cautionary tale but no transferable tool they could not already assemble from standard practice.

## 3. Strengths

1. **Exemplary disclosure culture.** The paper discloses its own researcher degrees of freedom (outcome-chosen Laplacian normalization, manuscript line 55; post-hoc quantile normalization, line 132), supersedes its own earlier erroneous results in the open (SI-N11 pseudotime correction, SI line 233; SI-N24C subsample artifact, SI line 374), and states verbatim that headline statistics are conditional on a construction chosen *after* observing the drug association (lines 48, 55). This is rare and valuable.
2. **Genuinely thorough construct control suite.** Directed configuration-model topology+sign null (1,000 rewires, p=0.001), signed-permutation null (p=0.001), rank-equalized amplitude-vs-wiring decomposition (0.158 vs 0.102 null; SI-N14e, SI line 283), five purity estimates, depth proxy, expression-permutation controls (SI-N14, lines 273–285). This is a model of how a descriptor *should* be stress-tested.
3. **Readout/panel decomposition is diagnostically informative.** Carrying one frozen score across GDSC ln(IC50), GDSC AUC, CTRPv2 IC50/AAC/GR_AOC, and PRISM (SI-N25, SI lines 379–390) cleanly localizes the association to growth-rate-confounded readouts — a substantive methodological observation about IC50-family estimands that transcends this score.
4. **Transfer tests are real, not rhetorical.** Frozen GDSC coefficients fail in GSE25066 (ρ=−0.06, line 134), the fixed construction is recomputed in two independent neoadjuvant cohorts (pooled OR=0.96, line 71), and expression surrogates fail a pre-specified transfer criterion (SI-N22C, SI line 343). Most descriptor papers never attempt this.
5. **Reproducibility infrastructure.** Cross-language (Python/R) verification at ρ=0.999999, checksum manifests, per-figure scripts, frozen reference quantiles for new-sample scoring (lines 172, 184; SI line 115).

## 4. Major concerns

### R2-M1 — The descriptor's novelty over the cited entropy literature is incremental, not a methodological advance

**Claim pointer.** "We introduce NetITH, the clipped spectral entropy of a sample-specific signed Laplacian built from a curated CollecTRI TF–target prior" (manuscript line 46); references [4–8] and [13–15] cite signaling entropy, differential network entropy, SCENT, graph von Neumann entropy, and Laplacian density-matrix formulations (lines 251–262).

**Verified evidence pointer.** SI-N18 (SI lines 307–309) admits the construction is "a clipped spectral entropy on a near-normalized spectrum, not a von Neumann entropy in the strict density-matrix sense"; SI-N16 (SI line 295) shows it correlates only ρ=0.193 with Teschendorff signaling entropy but also that TF-activity aggregates fail the same tests. The distinct component over Banerji/Teschendorff-style signaling entropy is essentially: a signed (not stochastic) Laplacian, eigenvalue clipping to fix indefiniteness, and a curated rather than correlation-derived topology. Each is a defensible engineering choice; none is a conceptual advance — the sign-and-clip construction is an ad hoc patch for the fact that signed Laplacians are indefinite, with ε up to 18.26% of spectral mass (SI line 309). Novelty therefore rests on the *combination*, and the paper itself provides the strongest argument that the combination buys little: "NetITH is only weakly correlated with signaling entropy (ρ=0.193)" yet does not outperform MAD (see R2-M2).

**Blocking: Yes** — for acceptance at the *Patterns* originality bar, the authors must articulate what is methodologically new beyond assembling existing pieces, or reframe the paper around the audit list as the primary contribution.

### R2-M2 — By the paper's own numbers, the score is dominated by a trivial baseline and adds ~nothing predictively; the residual contribution is the audit list, which is not yet validated

**Claim pointer.** "NetITH ... does not exceed same-gene expression dispersion" (line 36); "NetITH added only modest predictive increment ... (mean ΔR²=0.0019 ...)" (line 115); Table 2 Test 2 verdict "Not superior: 0.232 vs 0.274" (line 141).

**Verified evidence pointer.** Focused-gene MAD median ρ=0.274 vs NetITH 0.232 (line 61); scalar census baselines ρ=0.357–0.384 vs 0.232 (line 145; SI-N20, SI line 323); NetITH exceeds same-set MAD in only 13% of 500 random sub-network draws (line 107; SI-N26, SI line 394); lineage-residualized association falls to partial ρ=0.052 with 5/286 FDR<0.05 (line 69; SI-N3, SI line 157). The descriptor's differentiator is reduced to "directional uniformity" — 286/286 positive — but SI-N14(a) shows 8% of degree-preserving *null* networks also achieve 286/286, and 98.3% of nulls have ≥281/286 positive (SI line 273), so directional consistency is substantially a property of the shared expression/degree scaffold, not the curated edge set.

**Blocking: Yes** — once the drug association is accepted as mostly lineage + amplitude + readout artifact, the paper's claim to importance reduces to the audit list; the authors should either elevate and validate the checklist or concede the descriptor is a negative exemplar.

### R2-M3 — The four-test audit list is a good checklist but an unvalidated instrument; the calibration evidence is statistically negligible

**Claim pointer.** "a provisional four-test audit list ... can be run on any proposed network-state score" (line 25); "sensitivity and specificity 1.0 for the external-system transfer test, but with two positives the exact-binomial 95% lower bounds are 0.16 and 0.48" (line 145).

**Verified evidence pointer.** SI-N21 (SI lines 133–137): seven-member panel, two transfer-positive members, five negative; summed pass/fail gives ROC AUC=0.4. With 2/2 positives, the 95% lower bound on sensitivity (exact binomial) is 1−0.05^(1/2)≈0.22 by the standard rule-of-three / Clopper–Pearson convention — the authors' stated 0.16 is conservative but in the same negligible regime; either way the calibration cannot discriminate a real instrument from chance-level performance. Moreover Tests 1–3 (degree-preserving null, baseline comparison, covariate confounding) are individually standard controls any careful study runs; the only novel packaging is the quartet plus provisional gates. The honest "provisional" labeling does not change the fact that the headline deliverable is an unvalidated checklist.

**Blocking: Yes** — as the surviving primary contribution, the audit list needs a materially larger, pre-registered calibration panel (dozens of descriptors with literature-established transfer labels across ≥2 arenas) or a reframing as community guidance/best-practice rather than a validated method.

### R2-M4 — The defining construction is outcome-selected, and the paper never fully grapples with what that implies for interpreting every downstream number

**Claim pointer.** "The non-normalized form was adopted as the primary construction after observing that contrast — a researcher degree of freedom disclosed here" (line 55); "all headline statistics are conditional on that choice; we report this as a limitation rather than correct for it" (line 48).

**Verified evidence pointer.** SI-N18 (SI line 307): normalized Laplacian gives median ρ=−0.127 with 4/286 positive vs +0.232 with 286/286 for the non-normalized form. The entire drug-association phenomenon — the paper's central object — exists under exactly one of two standard constructions, chosen because it produced the phenomenon. Disclosing this is laudable, but it is not "a limitation"; it means every reported ρ and FDR count is conditioned on selection, and naive CIs/p-values throughout are anti-conservative. The manuscript does not attempt even a simple selection-adjusted sensitivity (e.g., a Bonferroni over the two construction choices would leave the raw association intact but is never applied), and the normalized construction is buried as "co-primary sensitivity" rather than an equal-weight estimand.

**Blocking: No** for correctness (disclosure is explicit and honest), **Yes** for framing if the paper retains any positive-association emphasis in title/highlights; the remedy is rhetorical repositioning plus one explicit selection-adjusted statement.

### R2-M5 — Internal tension: "proliferation does not account" for the drug association vs the paper's own readout-level evidence

**Claim pointer.** "Proliferation does not account for the drug association: an expression metagene mediates a minority of it (SI-D1) and measured doubling time is uncorrelated with NetITH (SI-N25)" (line 105).

**Verified evidence pointer.** SI-N3/SI-N19 (SI lines 155, 315): the same note concedes "the AUC-readout collapse and the PRISM null constitute stronger, readout-level evidence that the ln(IC50) association is substantially proliferation-confounded." The doubling-time argument is a non-sequitur: Hafner et al. [18] proliferation confounding acts through the assay window and dose–response fitting (IC50 vs AUC vs GR metrics), not through a per-line doubling-time covariate of the score — and indeed the authors' own CTRPv2 GR_AOC analysis attenuates the association to ρ=0.063 raw / 0.026 lineage-adjusted (SI line 387), exactly as the growth-rate-confounding hypothesis predicts. The doubling-time null does not exculpate proliferation; the GR-metric result incriminates it.

**Blocking: No** (the data are all disclosed; this is an interpretation correction the authors should make in the Discussion).

### R2-M6 — Residual circularity in the focused-set provenance for the single-cell outcome analysis

**Claim pointer.** "It was therefore not selected on drug response, but it was selected on the compendium later used for the patient-level NetITH_E comparison" (line 178).

**Verified evidence pointer.** SI-M1 (SI line 24): the 239-gene focused set was selected via HVGs from the same 7-cancer single-cell compendium in which the only nominally significant outcome association (NetITH_E, d=0.62, p=0.017, line 98) was later found. Gene-set selection on the evaluation data inflates even unsupervised selections; combined with the association's non-replication (five cohorts, none significant; SI line 239) and non-robustness to covariate adjustment (OR 0.72, p=0.59; SI-N22D, SI line 345), the NetITH_E result should be labeled exploratory-selection-affected, not merely exploratory.

**Blocking: No** — flagged because the current "not selected on outcome" phrasing understates the circularity.

## 5. Minor comments

- **R2-m1 — Terminology: "von Neumann entropy."** The paper repeatedly calls the score von Neumann entropy (e.g., line 178, SI line 10) while SI-N18 documents it is a clipped spectral entropy on a spectrum summing to 1+ε (median ε≈2%, max 18%). Recommend renaming throughout (e.g., "clipped Laplacian spectral entropy") and reserving "von Neumann" for the strict density-matrix construction.
- **R2-m2 — Naming collision: NetITH_E is not NetITH.** Line 98 defines patient-level NetITH_E as a Shannon entropy of the within-patient entropy distribution — a different functional of a different distribution — and it alone carries the only positive outcome association, while all vN variants are null (d≤0.08). Readers will conflate them; the shared branding should be changed or the dependence stated in the Abstract/Highlights.
- **R2-m3 — "Proliferation metagene" is four genes.** MKI67/PCNA/MCM2/TOP2A as the sole proliferation proxy (line 57; SI line 113) is thin for a mediation claim; the 14.8% mediated proportion is proxy-dependent. Either use a validated proliferation signature or soften the claim.
- **R2-m4 — Cover letter is stale and journal-mismatched.** `COVER_LETTER.md` is marked "SUPERSEDED," is addressed to *Nature Computational Science*, and advertises the abandoned "Therapeutic Paradox / NER" framing (lines 1, 5, 19) — including claims the current manuscript explicitly retracts (e.g., "8/14 (57.1%) predicted synergies," cover line 19 vs. "1/11 strict, p=0.75," line 90). The submission package needs a correct *Patterns* cover letter; the old one should not circulate to editors/reviewers.
- **R2-m5 — Headline statistics quote the primary pipeline while the harmonized pipeline differs slightly.** E.g., 286/286 positive (line 55/69) vs 285/286 on the 918-line set (SI line 383), and 276 vs 274 FDR calls. Both are "correct on their own inputs" (SI line 390), but the main text should either footnote the harmonized values or state which pipeline each headline number uses.
- **R2-m6 — "≈19 effective independent tests" is asserted via Cheverud–Nyholt** (line 69) from median |ρ|=0.43 between drugs; a one-line statement of the mapping (or the computed eigenvalue variance ratio) would let readers verify the factor-of-15 reduction.
- **R2-m7 — CTRPv2 IC50 is 65% censored** (SI line 390): "64.7% of cell-line × drug pairs have a finite recomputed IC50," and published EC50 gives ρ=0.063 not 0.194. The main text (line 69, Table 1) cites the recomputed-IC50 figure without the censoring fraction; add it inline, since 35% censoring is a first-order estimand difference.
- **R2-m8 — Sign-decomposition percentages may overclaim precision.** "Curated sign pattern adds 0.058 (25%) ... coherent signing accounts for 0.168 (72%)" (line 61; Fig. S4B, SI line 456) — these are nested-contrast fractions of a nonlinear quantity; the caveat is present but the percentages are likely to be quoted out of context. Consider reporting only the three median-ρ values.
- **R2-m9 — Matched-scaffold caveat is buried.** The signaling-entropy benchmark uses a correlation scaffold, not the CollecTRI graph (line 145; SI-M3, SI line 32), so the "NetITH shows the higher median drug association" claim (line 61) confounds scaffold and functional. Ideally rerun signaling entropy on the same node set, or demote the comparison to illustrative (as SI does).
- **R2-m10 — Length and hedging density.** The manuscript is ~3,500 words of main text + 27 SI notes + 31 tables; virtually every positive sentence is followed by a retraction clause. This is honest but exhausting; a two-column "finding / boundary" summary figure would serve nonspecialists better than the current paragraph structure.

## 6. Technical failings roll-up

- Outcome-selected primary construction (non-normalized Laplacian) with no selection-adjusted inference; all headline p-values and FDR counts conditional on the choice (line 55; SI-N18).
- Not a true von Neumann entropy: indefinite signed Laplacian handled by eigenvalue clipping, spectrum normalized to 1+ε (max ε=18.26%); terminological mislabel throughout (SI-N18, line 309).
- Headline GDSC association collapses under lineage residualization (0.232 → partial 0.052; 276 → 5 FDR-significant), under readout change (ln(IC50) → AUC: 0.232 → 0.022), in PRISM (0.002; 0/1,482), and under growth-rate correction (GR_AOC 0.063) (line 69; SI-N25).
- Score does not beat expression MAD on its own gene set (0.232 vs 0.274) nor random same-size CollecTRI sub-networks robustly (96th percentile, p=0.042; exceeds same-set MAD in only 13% of draws) (SI-N26).
- Incremental predictive value over lineage+expression features: mean ΔR²=0.0019 (line 115).
- Focused 239-gene set selected on the same compendium later used for the sole positive single-cell outcome signal (line 178); that signal fails covariate adjustment and external replication (SI-N22D; SI line 239).
- Four-test audit list calibrated on 7 members/2 positives; summed test status does not separate the panel (ROC AUC=0.4) (line 145; SI-N21).
- Spatial claims are single-section, Moran's I≈0.98, and do not survive block permutation (p=0.73) — already conceded (line 101; SI-N12).
- No independent test set for ML models; out-of-fold R²=0.04 for the 4-TF model; coefficients do not transfer (ρ=−0.06) (line 184).
- Coverage failure mode: CRC/LUAD Visium retain 0–3 edges; single-cell fixed networks retain 56–190 of 239 genes — the "fixed network" is not fixed across platforms (SI-N12, SI-N24).

## 7. Five-axis assessment

**Originality.** Weak-to-moderate. Every mathematical ingredient is published: graph von Neumann entropy (refs 13–15), signaling/differential network entropy (refs 4–7), SCENT (ref 8), CollecTRI (ref 12), degree-preserving nulls, and GR metrics (ref 18). The novel combination — signed expression-weighted Laplacian + clipping on a curated TF prior — is a reasonable engineering synthesis, but the sign-and-clip fix is ad hoc, the score correlates ρ=0.193 with a decade-old comparator without beating MAD, and the paper's own census shows generic expression dispersion dominates it in raw association. The genuinely novel object is the four-test audit list, which is a synthesis of standard controls into a checklist rather than a new method, and is validated on only seven members.

**Scientific importance.** Moderate as a cautionary artifact; low as a discovery. Every substantive biological claim is null or construction-dependent: survival HR=0.953 (p=0.118), neoadjuvant pooled OR=0.96, immunotherapy response OR=0.88 (p=0.36), PRISM null, single-cell signal unreplicated, spatial gradient not surviving autocorrelation correction. The most exportable scientific findings are (i) that IC50-family readouts carry a shared proliferation/growth confound detectable by readout-switching — a useful methodological observation — and (ii) that cross-system transfer of expression-derived network scores fails almost universally (Test 4), which is a real, if pessimistic, result worth the field knowing. Neither requires NetITH per se.

**Interdisciplinary readership.** Moderate. The meta-level lesson — "characterize a score before adopting it" — generalizes beyond cancer biology, and the audit-list framing invites reuse on any network-state descriptor. But the evidentiary core is dense pharmacogenomics (GDSC/CTRPv2/PRISM estimand minutiae), and a general *Patterns* reader will struggle to extract a portable algorithm or practice beyond "run null models and external checks."

**Technical soundness.** High in execution, with serious but disclosed caveats. I found no arithmetic errors I could verify; cross-implementation agreement (ρ=0.999999), per-analysis scripts, and supersedure of internal inconsistencies are exemplary. The unresolved soundness issues are the outcome-selected construction (R2-M4), the spectrum not summing to one (R2-m1), selection-data circularity for NetITH_E (R2-M6), and the interpretive inconsistency around proliferation confounding (R2-M5). All are documented by the authors themselves; none appears to be an error of computation.

**Readability for nonspecialists.** Mixed. The "Bigger picture" and "Take-home message" are clear and refreshingly candid, and Table 1's boundary matrix is a genuinely good communication device. However, the prose is dense with hedge-stacked clauses ("reported for transparency, not interpreted as..."), the variant nomenclature (NetITH, NetITH_E, phospho-NetITH, normalized/non-normalized, co-expression, rank-equalized) is hard to track, and the SI's 27 notes assume a specialist reader. Restructuring around the audit list with the NetITH case study compressed would improve accessibility substantially.

---

**Summary recommendation to the editor:** The manuscript is a rare example of full-spectrum negative-result disclosure and would make an excellent methods-practices or "audit framework" contribution — but as submitted it is an incremental descriptor whose own authors demonstrate it does not work, appended to an unvalidated checklist. If the authors reframe around the audit list, expand its calibration panel beyond two positives, correct the von-Neumann terminology, and reconcile the proliferation interpretation, a resubmission could merit reconsideration; in its current form it does not meet the *Patterns* bar for a major methodological advance.
