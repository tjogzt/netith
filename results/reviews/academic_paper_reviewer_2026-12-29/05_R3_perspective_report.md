# Perspective Review Report (R3 seat)

## Manuscript information
- **Title:** NetITH: transcription-factor network entropy with lineage-, readout- and panel-dependent drug associations and a provisional four-test audit list
- **Target:** Patterns (Cell Press), Research article
- **Review date:** 2026-12-29
- **Round:** Round 1, full panel

## Reviewer information
- **Role:** Peer Reviewer 3 — Perspective Reviewer
- **Identity:** Translational cancer genomics / clinical AI researcher; biomarker evaluation, health-data reproducibility, evidence appraisal.
- **Review focus:** Cross-disciplinary relevance; whether the framing, constructs and the proposed four-test audit list are actionable, testable and generalizable beyond this pharmacogenomic arena; clinical/practical implications; stakeholders, harms and overinterpretation; the epistemic assumptions that make a negative result into a "contribution".
- **Not my job (and not done here):** detailed statistical reanalysis, methods audit of the survival/meta-analysis pipeline, or exhaustive TF-network/drug-response literature. Numbers below are quoted from the manuscript, not recomputed. SI-N21 and DSML rubric wording were read only as quoted in the main text.

---

## 1. Recommendation

**Major Revision** (confidence: 4/5).

The empirical work is unusually complete, candid and well-boundaried: the boundary matrix (Table 1), the provenance tables (Tables 3–4) and the explicit "what would overturn this" paragraph are the kind of self-auditing I would want more submissions to contain. My recommendation is not driven by the negative result — the negative result is a legitimate and valuable finding.

It is driven by the paper's **stated principal contribution**, the four-test audit list, which is offered "for evaluating any network-state descriptor before cross-system use" and is: (a) mis-specified relative to the paper's own evidence — its confounding test omits lineage, the one confounding variable the paper shows destroys the association; (b) unvalidated in its own reported pilot (sensitivity 0.5, exact-binomial lower bound 0.10; summed pass/fail status did not separate a seven-member panel, ROC AUC = 0.4) without that result ever appearing on a framing surface (Summary, Bigger Picture, Highlights, Table 2); and (c) presented as the main figure-level output of a paper whose four main figures contain no figure of it (Fig. 4 is instead devoted to the least-validated analysis).

The fix does not require new data collection; it requires recalibrating the instrument against the paper's own failure modes and re-framing. That is major, not minor.

---

## 2. What the paper means beyond its immediate domain

If read against what it shows rather than what it claims to deliver, this paper has three transferable messages that are more portable than the audit list:

1. **The signal can be in the scaffold, not in the biology.** A degree-preserving rewiring of the same TF–target prior reproduces 281/286 (98.3%) directional consistency, and 8% of rewired null networks reach 286/286 (Results, p.5). This is a direct warning to the very large literature of "score X correlates with drug response across all/most compounds" claims: directional uniformity is nearly free in this design. This single observation deserves to be a headline; it is the most reusable thing in the manuscript for computational biology outside TF networks.
2. **Underspecification, not a null.** A defensible normalization switch moves the association from median ρ = +0.232 (286/286 positive) to ρ = −0.124 (4/286 positive) (p.3). The scientifically honest statement is that the sign of the association is *not identified* given the class of analytic choices — an underspecification finding (a live concept in ML, and recognizable in biostatistics as multiverse/specification-curve analysis). The paper never names this, and naming it would make the contribution legible to data-science method developers in a way the "four-test" label does not.
3. **A provenance ledger is the most generalizable artifact here.** Tables 3–4 (which decision was pre-specified, which was made after seeing the outcome, and the consequence of each) are a discipline-agnostic practice: no graph, no drug panel and no network prior are needed. This, not the checklist, is what I would expect other data-science communities to adopt from this paper.

For clinical biomarker developers, the operational message is also clean and worth stating explicitly: a score can show a 276/286 FDR-significance pan-drug association, 286/286 directional consistency, and orthogonality to purity, while still failing to beat same-gene expression dispersion, collapsing after lineage adjustment (median partial ρ = 0.052, 5/286 FDR<0.05, p.8), and providing ΔR² = 0.0019 incremental prediction. Any one of those headline numbers, quoted alone, would look like a biomarker.

---

## 3. Strengths

- **S1 — Boundary matrix with per-system verdicts.** Table 1 gives the association, the direction and the specific numbers for GDSC, PRISM, CTRPv2, TCGA OS, two neoadjuvant cohorts and IMvigor210 in one place, including the negatives (PRISM null under both expression sources; AUC null). **Evidence anchor:** `table: Table 1 (p.15), all rows`.
- **S2 — Open disclosure of an outcome-chosen primary construction.** The Introduction, Definition, Table 3 and Table 4 all state that the primary construction was adopted after inspecting the drug association. **Evidence anchor:** `text: p.3 "a post hoc choice that we disclose; the normalized form is reported as a co-primary sensitivity construction"`.
- **S3 — Explicit falsifiers.** A dedicated paragraph names the three observations that would overturn the boundary conclusion. **Evidence anchor:** `text: p.20 "Three observations would overturn the boundary conclusion"`.
- **S4 — Restraint on interpretation of clinical signals.** IMvigor210 OS HR = 1.14 (p = 0.036) is reported "for transparency, not interpreted as treatment benefit or harm"; no clinical adoption is recommended. **Evidence anchor:** `text: p.13 "reported for transparency, not interpreted as treatment benefit or harm"`.
- **S5 — Honest reporting of the checklist's own failed calibration.** Sensitivity 0.5, specificity 1.0, lower bound 0.10, AUC 0.4, "the test may be stringent for context-dependent measures". **Evidence anchor:** `text: p.20 "sensitivity 0.5 and specificity 1.0 for the external-system transfer test"`.
- **S6 — Reproducibility infrastructure.** Open code, archived network snapshot, 17 dataset citations with accessions and dates, SHA-256 manifests. **Evidence anchor:** `dataset: refs. 31–47 indicate dataset citations with accessions; Data and Code Availability (p.21)`.

---

## 4. Issues

### P-C1 (CRITICAL) — The four-test audit list is mis-specified against the paper's own evidence: Test 3 omits the confounding variable that actually destroys the association

**Location:** Table 2, Test 3 (p.18); Results p.8; Criteria for a transferable association (p.14); Summary p.2; Bigger Picture p.1.
**Evidence:** Table 2 defines Test 3 as `text: p.18 "Is the descriptor orthogonal to purity and depth?"` with NetITH's status "Pass at pooled level; max abs(ρ)=0.093". Separately, the paper's own decisive result is lineage: `text: p.8 "median partial ρ=0.052 ... with only 5/286 drugs retaining FDR<0.05"` and `text: p.8 "lineage identity accounts for much of the association"`. The paper in fact already uses a stricter rubric — `text: p.14 "a within-lineage residual association after lineage adjustment"` — as the first of three criteria for transferability, so the four-test list and the paper's own transferability logic disagree.
**Why it matters:** Applied exactly as written, the published checklist would return **pass** on Test 1, **pass** on Test 3 (pooled), **diagnostic** on Test 2 and **fail** on Test 4 for a descriptor whose headline association the authors themselves attribute largely to tissue of origin. A reader from another community who adopts the list would therefore certify a lineage-driven score as "confounder-clean." This is not a hedged limitation; it is the instrument failing on its own test case. Test 3's single `|ρ|>0.3` threshold is also arbitrary and is applied at the pooled level only.
**Proposed fix:** (i) Rebuild the list from the failure modes this study actually found, in this order: stratum-adjusted (within-lineage) association before the null test; analytic degrees of freedom / pre-specification of the construction; readout specificity; then the existing topology+sign null, scalar baseline and external transfer. (ii) Add an explicit item for "construction family documented, and the sign reported for at least one alternative defensible construction." (iii) Either drop the "any network-state descriptor" claim or state, in Table 2 itself, that this list was derived from one descriptor in one arena and omits the failure mode that mattered most here.

### P-M1 (MAJOR) — The "four-test" instrument has one screening gate, and its discriminating statistic is the one the paper elsewhere retracts

**Location:** Table 2 (pp.17–18); Construct Controls p.5; Discussion p.13; Limitations p.16.
**Evidence:** Table 2 labels Test 2 and Test 4 `text: p.17 "Diagnostic (no validated gate)"` and Test 3 a provisional pooled-level rule. Only Test 1 has a stated gate. The gate's margin is 0.232 versus null means of 0.127–0.140 (Fig. 1D; Table 2) — a gap of about 0.09 in ρ on a scaffold the null networks share. Meanwhile the repeatedly cited "differentiator" for NetITH is directional uniformity, which the paper itself attributes to the scaffold: `text: p.5 "The null networks themselves average 281/286 (98.3%) directionally positive ... the discriminating quantity is association strength, not direction"`, yet p.5, p.13 and the Limitations (p.16) still cite "carries directional uniformity (286/286)" to separate NetITH from scalar baselines (270/286) and other descriptors (274–275/286).
**Why it matters:** A method developer outside cancer biology will read Table 2 as a four-item instrument; it is in fact one gate with a modest margin, two described diagnostics, and one provenance item. The one differentiator the paper leans on is smaller than the discipline's own confidence interval around the null scaffold (98.3% vs 100%). An instrument whose own authors retract one of its two discriminators and whose pass/fail sum gives AUC = 0.4 cannot separate "valid", "invalid" and "context-dependent" descriptors — which is the entire use case claimed for it.
**Proposed fix:** Report the false-positive rate of the gate when the descriptor is replaced by a label-permuted (null) score; report each of the 11 calibration members' pass vectors in a main table; drop "directional uniformity" as a differentiator wherever it is used against scalar baselines, or confine it to comparisons where the matched null was also computed; if no gate survives, call the artifact a "reporting template" and drop "test".

### P-M2 (MAJOR) — Hidden assumption: disclosure of an outcome-chosen construction is treated as equivalent to pre-specification, and the negative is presented as a boundary of the biology rather than a property of analytic choice

**Location:** Introduction p.3; Construction-selection sensitivity p.6; Summary pp.1–2; Results p.14 and Table 1.
**Evidence:** `text: p.3 "the primary construction was adopted after inspecting its drug association"`; `text: p.6 "it remains conditional on the construction family, however, because the normalized construction itself produces a null association"`; `text: p.2 "survives split-sample selection across z-clip, sign-handling and normalization variants (selection-adjusted p=0.002)"`. The split-sample exercise resamples the same 1,013 lines and adjudicates only six enumerated variants.
**Why it matters:** Three assumptions are doing unearned work. (a) *Transparency substitutes for pre-specification.* It does not: a disclosed post hoc choice still leaves the estimand selected, and the 200-split exercise cannot answer a reader's real question ("would a different, equally defensible analyst get the opposite sign?") — the paper's own normalized variant answers yes. (b) *That the boundary matrix characterizes network-state scores.* It characterizes the selection path of one descriptor on one prior; readers outside the field will generalize it. (c) *That the negative is a biological boundary.* Given (a), the definable claim is non-identifiability under analytic choice — an underspecification result, which is both more honest and more transferable.
**Proposed fix:** State the estimand as underspecification explicitly; add a short paragraph positioning this against multiverse/specification-curve and ML underspecification practice; state what *is* identified (the score does not exceed same-gene dispersion under any variant tested; no clinical association replicates) versus what is not (the sign/magnitude of the raw drug association). Consider retitling away from "provisional four-test audit list" toward the boundary/underspecification finding.

### P-M3 (MAJOR) — Display and evidence allocation contradict the stated contribution

**Location:** Fig. 4 (p.12) and its caption; Results pp.13–14, p.20; Tables 2–4; SI-N21.
**Evidence:** One of four main figures is the NER hypothesis-generation module, whose own external check is negative: `text: p.12 "6/11 permissive, 1/11 strict; degree-matched permutation p=0.75"`, and whose axis label invites a therapeutic reading — `figure: Fig. 4C x-label "predicted sensitization upon NetITH reduction"` — while the text concedes `text: p.14 "causal support is lacking"`. The audit list — the described principal output — has no main figure; its calibration (AUC 0.4; sensitivity 0.5; lower bound 0.10) sits in a single paragraph on p.20 and in SI-N21.
**Why it matters:** With 4 figures and 4 tables, the visual takeaway for a busy reader is Fig. 2B (276/286 FDR<0.05; 286/286 positive) and Fig. 4 (a ranked list of 286 drugs with JQ1, talazoparib, ABT737 at the top). That is exactly the overinterpretation the paper spends 20 pages guarding against, produced by its own layout. For a translational reader, "reduce NetITH to sensitize" is a therapeutic hypothesis with no supporting causal experiment and a failed concordance check.
**Proposed fix:** Move NER to the supplement (or retain one panel carrying an explicit "primary validation failed (p=0.75)" banner); promote the audit list to a main figure that includes, in the same panel, the calibration results (AUC 0.4, sensitivity 0.5, exact CI) and the per-member pass matrix; keep the "no clinical adoption" sentence in the Summary.

### P-M4 (MAJOR) — The audit list contains no clinical-utility item, and its four tests are offered as if they were a sufficiency gate

**Location:** Table 2 (pp.17–18); Summary p.2; Bigger Picture p.1.
**Evidence:** `text: p.2 "for evaluating any network-state descriptor before cross-system use"`. Table 2's four tests are topology/sign null, dispersion baseline, purity/depth orthogonality and external transfer. Discrimination, calibration, decision-curve net benefit, prospective validation, and subgroup/ancestry performance are absent — the paper itself says calibration slopes and Brier scores "were not estimated" (p.14) and that decision-curve results are cancer-type dependent (SI-N5).
**Why it matters:** This is the highest-consequence framing gap for a translational audience. A "network-state descriptor audit" with no clinical-utility item, published in a journal read by translational and clinical-AI groups, can be cited as "passed the four-test audit" in support of clinical readiness — the one inference the paper explicitly forbids. It is also the gap a developer would ask about first: what evidence tier moves a score from "passes the audit" to "usable"?
**Proposed fix:** Add one sentence to the Summary and to Table 2: the four tests are necessary preconditions for cross-system *interpretation* and are explicitly not sufficient for clinical use; any clinical claim requires calibration, discrimination and decision-analysis evidence in a uniformly treated, ancestrally representative cohort. Ideally add a fifth, named "clinical-use gate" row pointing at those requirements.

### P-M5 (MINOR) — DSML 3 is a readiness signal that conflicts with the paper's own conclusions

**Location:** Data science maturity statement, p.2.
**Evidence:** `text: p.2 "DSML 3 (Development/pre-production)"` versus `text: p.13 "we do not recommend clinical adoption of NetITH for prognostication or treatment selection at this stage"` and `text: p.2 "it is not a validated reporting standard"`.
**Why it matters:** The DSML label is one of the few machine-readable maturity signals in the journal; readers and reviews will quote "DSML 3" without the caveats. A null result plus an instrument at pilot/illustration stage is more naturally DSML 2. (I did not verify the journal's current DSML rubric wording — flagged as not verifiable.)
**Proposed fix:** Justify DSML 3 explicitly against the rubric's definitions, or downgrade to DSML 2 with one sentence explaining that the descriptor is characterized but not demonstrated ready for translation.

### P-m1 (MINOR) — No engagement with the reporting/validation literature, in a paper whose deliverable is a checklist

**Location:** References, pp.24–26; whole Introduction/Discussion.
**Evidence:** `absence: reference list and Discussion — expected engagement with reporting/validation checklists (TRIPOD, REMARK, PROBAST, prediction-model external validation) and with multiverse/underspecification/benchmarking methodology; checked full 47-item reference list and body text; 17 of the 47 are dataset citations, none of the remaining 30 is a checklist, validation-methodology, or benchmark-discipline source`.
**Why it matters:** For a claim that the list serves "any network-state descriptor", the tests need to be positioned against ~15 years of work on what goes wrong when a score is moved to a new system. As written, three of the four tests will read to a methods audience as textbook (permutation null, simple baseline, confounder check, external validation), which raises the question of what the new item is. The honest answer may be "the joint topology+sign null and the directional/strength distinction", and the paper should say so.
**Proposed fix:** One paragraph, with citations, mapping each of the four tests to the established item it corresponds to and naming the increment; cite where the field's checklists have and have not changed practice.

### P-m2 (MINOR) — The name asserts the construct the paper says it does not measure

**Location:** Definition, p.3.
**Evidence:** `text: p.3 "its ITH component recalls the project's origin in intratumoural heterogeneity (ITH), which NetITH does not measure directly"`.
**Why it matters:** In any cross-disciplinary corpus, "NetITH" will be retrieved and cited as an intratumoural-heterogeneity measure. That is a citation-level conflation risk the paper has already identified and then left standing.
**Proposed fix:** Rename, or carry the disambiguating clause into the title and Summary.

### P-m3 (MINOR) — Effect sizes are communicated in ρ without a variance equivalent

**Location:** Summary, pp.1–2.
**Evidence:** `text: p.1 "median Spearman rho=0.23 for ln(IC50)"`; ρ = 0.232 corresponds to ≈5.4% shared variance (0.194 → ≈3.8%), computed here; the incremental figure ΔR² = 0.0019 appears only on p.14.
**Why it matters:** A clinical reader will read ρ = 0.23 as "moderate association". The paper's own conclusion is that it is approximately negligible in predictive terms; the Summary should carry that in the units a clinician reads.
**Proposed fix:** Add "≈5% of variance" to the Summary and the ΔR² figure.

### P-m4 (MINOR) — Three partially overlapping rubrics

**Location:** "Criteria for a transferable association", p.14; Table 2, pp.17–18; Item 0, p.16.
**Why it matters:** A user cannot tell which instrument is authoritative, and the only rubric that would actually have caught NetITH's failure (within-lineage residual) is not the one advertised in the title.
**Proposed fix:** Merge into one table with a mapping, or state explicitly which rubric is the deliverable and rename the others as diagnostics.

---

## 5. Cross-disciplinary and practical implications; is the audit list actionable, testable and generalizable?

**Implications outside cancer biology.**
- For computational biologists working on network and embedding scores: the degree-preserving null result (98.3% directional consistency from the scaffold alone) should be widely adopted as a routine check. This is the paper's most transferable empirical finding.
- For data-science method developers: the useful object is the *provenance ledger* (Tables 3–4) and the underspecification demonstration (a sign flip from a defensible normalization), not the checklist. A ledger requires no domain prior and generalizes immediately to imaging, EHR scores, protein-language-model scores, foundation-model embeddings.
- For clinical AI and regulatory science: the paper is a well-documented case of a score that would pass a naive "is it orthogonal to purity and depth?" screen and fail the questions regulators ask (lineage confounding, calibration, decision utility). That case is worth citing.

**Is the four-test list actionable?** Partly. Actionable only inside an arena that supplies all four inputs: a trusted signed prior graph, a degree-matched null generator, purity/depth estimates, and a second independent system with matched response. Outside pharmacogenomics, "purity" has no analogue, the "prior" is often unavailable (and where a prior exists, Test 1 then conflates prior quality with descriptor validity), and the claim `text: p.16 "each is computable from public data"` is arena-bound. A lab with a new score may have no external system at all — for them Test 4 returns "fail" when the truth is "not yet testable", and the authors concede `text: p.20 "the uniformly high Test-4 failure rate suggests the test may be stringent for context-dependent measures"`. A gate that nearly all candidates fail has no discriminative value.

**Testable?** Only Test 1 has a stated numeric rule and a demonstrated (if modest) margin. Test 2 and Test 4 are explicitly "diagnostic (no validated gate)". Test 3's threshold is unvalidated and its coverage is incomplete (P-C1). The paper's own pilot yields sensitivity 0.5 (lower bound 0.10), specificity 1.0, and AUC 0.4 for summed pass/fail status — i.e. the instrument's reported discrimination is at or below chance in a seven-to-eleven-member panel. The right statement for a broad readership is: "this list has not yet been shown to discriminate; it is a reporting prompt."

**Generalizable?** Untested by the authors' own statement (`text: p.20 "generalization to other arenas is untested"`). I also note the list is calibrated exclusively against literature-positive signatures in one cohort (GSE25066) whose own "literature-positive" labels are partly contested by the results (two of four fail to replicate; p.20). That circularity — validating a transfer criterion on literature-expected directions in the same small cohort — limits external validity in a way the text acknowledges but the front matter does not.

---

## 6. Missing stakeholder perspectives; potential harms and overinterpretation

**Missing or under-served stakeholders.**
- **Clinical biomarker developers / laboratory medicine.** No statement of the evidentiary bar for clinical use (calibration, discrimination, decision analysis, prospective validation, subgroup/ancestry performance). The paper says what NetITH does not support but not what a network-state score would have to show. This is the most consequential omission for a journal with translational readership.
- **Data-science method developers outside biology.** No positioning against benchmark discipline, underspecification, selective inference, or data leakage. They will ask: what is new, given that permutation nulls, simple baselines, confounder checks and external validation are standard? Suggest naming the increment (joint topology+sign null; separation of direction from strength).
- **Data consortia and biobanks.** The 98.3% directional consistency of the null scaffold is a caution for anyone reusing GDSC/CCLE/TCGA-derived features: it shows how much apparent agreement a shared expression-and-degree scaffold can manufacture.
- **Editors and the negative-results literature.** The paper argues transparency makes a negative publishable; it could state the precondition (prospective registration of the analytic menu) — the evidence on checklists alone changing practice is weak, and the paper proposes a checklist without an adoption mechanism.
- **Patients/advocates.** Low direct risk (no clinical claim), but Fig. 4's "predicted sensitization upon NetITH reduction" framing could seed expectations of a therapeutic strategy ("lowering NetITH sensitizes tumours") with no causal support and a failed external concordance check.
- **Ancestry and population representativeness.** GDSC cell lines and TCGA are not ancestrally representative; "external-system transfer" here means a different platform or cohort in the same populations. If the list is offered for "any network-state descriptor", the absence of a subgroup/transportability item should be stated.

**Harms and overinterpretation.**
1. *Citation drift of "provisional".* Hedges do not travel. "Four-test audit list" in a title, with the calibration failure buried on p.20, is likely to be cited as a standard. Recommend a self-limiting sentence in the title/abstract and a named statement that the list has not been shown to discriminate.
2. *Certification by omission.* A four-test audit with no clinical-utility item can be cited as evidence of clinical readiness. Recommend P-M4's explicit necessary-not-sufficient sentence.
3. *Reuse of the score.* 276/286 FDR<0.05 and 286/286 directional consistency are visually and rhetorically prominent (Fig. 2B, Abstract's "median ρ = 0.23"), while the reasons they are not usable sit in the body. The Highlights are protective here (lineage; no gain over dispersion), which is the right choice — keep it that way, and do not add raw-count bullets.
4. *DSML 3* read as a readiness rating (P-M5).

---

## 7. What would change my recommendation

Toward **Minor Revision / Accept**:
- Rebuild the audit list from the paper's own failure modes: stratum/lineage-adjusted association, analytic-DOF/pre-specification, readout specificity, plus the existing topology+sign null, scalar baseline and external transfer (P-C1).
- Report the calibration transparently on a framing surface: per-member pass matrix, sensitivity/specificity with exact CIs, AUC (or a defensible substitute), and an adequately sized positive/negative reference set — or, if that is not feasible, state in the Summary that the instrument's discrimination is not established (P-M1).
- Add the necessary-not-sufficient / no-clinical-utility-item sentence to Table 2 and the Summary (P-M4); demote NER to the supplement and give the audit list a main figure (P-M3).
- Name the finding as underspecification and restate what is and is not identified (P-M2); cite the validation/checklist/underspecification literature (P-m1); justify or downgrade DSML (P-M5).

Toward **Reject** (I do not recommend it): if the authors retain "for evaluating any network-state descriptor before cross-system use" while leaving the omission of lineage confounding, the failed pilot discrimination, and the absence of any clinical-utility item unaddressed, then the paper's central claim is not merely unsupported but contradicted by its own results, and the appropriate editorial action is to ask for the paper to be re-presented as a single-descriptor boundary study without the audit-list claim.

---

### Verification notes
- Verified from the manuscript text: quoted phrases, section/page locators, 47-item reference list with 17 dataset entries, Supplementary Tables 1–30 and Figs. 1–17 referenced.
- Not verified (out of scope / not feasible in this seat): recomputation of any statistic; SI-N21 detail; the current DSML rubric; whether the 11-member control panel's positives would be judged positive by independent analysts. Marked "not verifiable" where relevant above.
- Read-only constraint respected: no manuscript, PDF, or source file was modified; this report is the only file written.
