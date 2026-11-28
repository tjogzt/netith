# Peer-Review Package — NetITH manuscript, final package (target: Bioinformatics, OUP)

Date: 2026-11-29. Internal simulated peer review, not an editorial decision.

## 1. Review setup

### 1.1 Input scope (frozen, checksummed)
| File | Role | Words |
|---|---|---|
| `MS_snapshot.md` | Main text: title page, abstract, Introduction, Results, Discussion, Online Methods summary, declarations, figure legends, references | ~7,900 |
| `SI_snapshot.md` | Supplementary Information: SI-Methods (incl. SI-M4), SI-Notes N1-N21, SI-Discussion D1-D3, figure legends S1-S15, table inventory S1-S27, code map | ~15,000 |
| `CL_snapshot.md` | Cover letter with manuscript-information block | ~930 |

SHA-256 of the three snapshots and of the three frozen reviewer reports are in
`INPUT_SHA256.txt` and `REPORTS_SHA256.txt`. Reviewer reports: `R1_report.md`,
`R2_report.md`, `R3_report.md`.

### 1.2 Assessment boundary
- Content, argument, statistics as stated, and readability were assessed from the frozen
  Markdown snapshots. Analyses were **not** re-run; the code repository and Supplementary Data
  were not executed; figures were **not** visible to the reviewers (legends only; the project's
  geometric verifier covers sizes but not semantics).
- External literature was not searched; where novelty or priority depends on the broader
  literature this is stated as an evaluation limit, not a finding.
- Journal rules were taken from archived OUP Bioinformatics author-guideline snapshots dated
  2025-04/08 (`GUIDELINE_NOTES.md`; live pages are Cloudflare-blocked). Limits not present in
  those snapshots (abstract word limit, reference style) are marked "not retrievable".
- Figures and tables were checked structurally (panel letters, citations, existence of image and
  table files); the build-level checks were run by the editor (main agent), not by the reviewers.

### 1.3 Independence
The three reviewer reports were generated in three isolated agent contexts that could not see
each other's output, and each report was frozen (checksummed) before synthesis. Reviewer 3
could not see figures; Reviewer 2 had no external-literature access; Reviewer 1 also had no
external access. The editor's forensic audit (§3.5) was run separately and its findings were
never fed back into reviewer contexts. Prior internal audits (BioHex rounds 1-4, 2026-11-28)
were not supplied to the reviewers.

### 1.4 Shared claim summary (what the manuscript claims)
1. NetITH — a clipped spectral entropy of a cohort-normalized, sample-specific signed Laplacian
   on a 239-node CollecTRI TF-target graph — is mathematically well defined and construct-valid
   (topology null, scalar baseline, confounding; Fig. 1).
2. It has one context-dependent association (higher NetITH with higher ln(IC50) in GDSC) that is
   readout-specific and does not replicate in PRISM; it does not beat a same-gene dispersion
   baseline in raw strength.
3. Clinical associations are context-dependent and largely inconclusive; determinants do not
   transfer under a fixed network (JUN-only R2 0.28 -> 0.126).
4. The transferable contribution is a provisional four-test evaluation checklist (Table 2),
   preliminarily calibrated on a six-descriptor census and a seven-member panel
   (sensitivity/specificity 1.0, exact-binomial 95% lower bounds 0.16/0.48).
5. All analyses are documented, seeds/versions are given, and data/code availability is
   described (GitHub tag + reviewer archive; Zenodo DOI deferred to formatting).

### 1.5 Missing materials (affect the review)
Manuscript figures as images; code repository and reviewer archive; per-drug n and gene lists;
the frozen archives; the live journal pages. Statements depending on these are framed as such.

### 1.6 Prior state of this package
The package was itself revised after simulated peer review: the deliverable was demoted from a
"reporting standard" to a provisional checklist with a decision-rule table, Methods detail was
moved to SI-M4 to meet the ~5,000-word Original Paper guidance, and 27 consistency defects were
fixed before this review. Those changes are visible in the snapshot; the reviewers were not told
about them.

---

## 2. Reviewer 1 — technical soundness (full report: `R1_report.md`, 1,911 words)

**Overall assessment.** An unusually candid manuscript that reports bounded/negative results at
full size and has an above-average control and reproducibility suite. The technical concerns are
substantive: the central drug association is computed under a construction selected by looking
at that same association; cross-system claims mix non-comparable constructs; partly overlapping
datasets are called independent replication; and the checklist calibration does not implement
the test it is said to calibrate. One concern is blocking (construction selection); the rest are
tractable by re-analysis or reframing.

**Intended audience.** Method developers and computational biologists working on
network/spectral descriptors; cancer systems-biology and pharmacogenomics groups; readers
interested in evaluation standards for omics-derived scores.

**Strengths.** Honest boundary reporting (PRISM 0/1,482; AUC collapse; DrugComb p=0.75;
GSE25066 null; frozen-coefficient transfer rho=-0.06; unreplicated single-cell result); broad
control suite (configuration-model and double-edge-swap nulls, sign permutation, activation-only,
two Laplacians, random TF subsets, z-clip, purity/depth); transparency about post hoc choices and
superseded analyses; tagged code, independent R implementation (rho=0.999999), seeds, checksums;
Table 2 is the right structure for an evaluation standard.

**Major Concerns**
- **R1-M1 (Blocking) — Construction selected on the same associations used as evidence.** The
  non-normalized Laplacian was adopted "after observing that contrast"; the z-clip sensitivity is
  monotone (median rho 0.185 at +/-2, 0.232 at +/-3, 0.247 at +/-4, 0.259 unclipped; SI-N14d) and
  the normalized alternative gives rho=-0.127 with 4/286 positive. Headline statistics (median
  rho=0.232, 276/286 FDR<0.05, 286/286 uniformity) therefore condition on an outcome-chosen
  construction; no selection-adjusted null is reported. "Well-defined" also lacks trace/degenerate
  diagnostics (Tr(L) distributions; the "trace<1e-10 assigned NetITH=0" rule has no frequency).
- **R1-M2 — The single-cell positive result is NetITH_E, not NetITH; pre-specification contradicted.**
  The outcome signal is carried by the Shannon-entropy construction NetITH_E (near-orthogonal to
  vN variants, rho=-0.05), while the Discussion says "single cells show better outcome with higher
  NetITH". "One pre-specified test" is juxtaposed with five constructions examined and Bonferroni
  p=0.086. Statistics are incommensurate: d~0.62 with 95% CI 0.37-0.87 implies a much smaller p
  than 0.017 under a normal approximation; beta=-0.99 has no defined model/units.
- **R1-M3 — "Independent" replication cohorts are constituents of the discovery compendium.**
  SI-M4 lists Tirosh [32] and Jerby-Arnon [33] as compendium constituents; SI-N11 then uses
  GSE72056 (Tirosh) and GSE115978 (Jerby-Arnon) as independent replication/localisation cohorts.
  The claim that "no independent cohort reproduced" the compendium result is therefore partly
  circular; the tumour-versus-immune localisation uses data inside the discovery set.
- **R1-M4 — The calibration panel does not exercise Test 4, and the census uses unequal null budgets.**
  Test 4 is frozen-parameter/fixed-construction transfer; the seven-member calibration instead
  scores gene-mean signatures within GSE25066 against literature-expected directions (both
  positives being canonical breast-cancer biology). "Sensitivity 1.0/specificity 1.0" cannot
  calibrate Test 4; the exact-binomial bounds are 0.16/0.48. The census gives NetITH 1,000
  rewires (p=0.002) but 50 for signaling entropy and DNE (minimum p~0.02), so "most consistent
  topology-null signal" is partly a design artefact. Test 3 is marked Pass although the EL
  per-cancer depth rho=-0.422 violates the |rho|<=0.3 rule (the pooled rho=-0.114 passes).
- **R1-M5 — The confounder adjustment is reported only as a directional count; headline FDR is
  unadjusted.** Abstract juxtaposes "264/286 after lineage adjustment; 276 FDR<0.05" although
  the FDR is raw; SI-N3 gives only sign retention, no adjusted effect size/CI/FDR. The 286
  correlations are dependent (~19 effective tests), so FDR belongs at drug-class level. Fig. 2B
  legend ("n=1,013" for the underlying correlation) conflicts with SI-M4 ("n reported per drug").
- **R1-M6 — Null-model estimands are mislabelled and one control is near-tautological.**
  "Amplitude-equalized" uses rank(|z|)/n, which preserves cross-node ordering (scale-free, not
  amplitude-free); the two-thirds wiring attribution rests on a 100-draw p=0.02. The
  expression-permutation control destroys the TF-target/gene matching that defines the score, so
  it is close to tautological. The "topology null" permutes signed weights onto rewired
  topologies (joint topology+sign null); the null maximum (0.237) exceeds the observed 0.232, so
  the pass is one draw deep and "robustly" is overstated. Symmetrizing A<-A+A^T discards
  regulatory direction.

**Minor comments (R1).** 8 items: IMvigor OS vs multivariable-response conflation; Table 1
"untreated course" despite 4,472 treated patients; cell-level pseudoreplication p-values
(GSE72056, Xenium); MAD-variant taxonomy and a directional-uniformity contradiction vs Fig. 3G;
causal-language slippage in SI-D2 vs SI-N7 and an IV estimate with an admitted exclusion-
restriction violation; availability gaps (archived inputs, Zenodo DOI, quoted PRISM 403, "GDSC GR
values not public" without a release); an irrelevant correlation-threshold sensitivity (the
primary construction has no correlation threshold); possible leakage in the top-1,000-gene Lasso
CV (selection outside folds).

**Five-axis assessment.** Originality 3/5; Scientific importance 3/5; Interdisciplinary
readership 3/5; Technical soundness 2/5; Readability for nonspecialists 4/5.

**Recommendation posture.** Internal major revision (not an editorial decision). R1-M1 is
blocking; R1-M2-M6 are tractable by re-analysis or rewriting (selection-aware inference;
corrected construction labels; exclusion of constituent datasets; honest "untested proposal"
framing of the checklist).

---

## 3. Reviewer 2 — originality and scientific importance (full report: `R2_report.md`, 1,800 words)

**Overall assessment.** Execution is unusually candid, but on originality and importance the
paper is weaker than the volume of its analysis suggests. NetITH is a modest sample-specific
application of published graph spectral entropy; it does not beat a same-gene dispersion
baseline (0.232 vs 0.274), its FDR count (276/286) is matched by census 800-gene MAD (277), it
fails transfer, adds dR2=0.0019 and is not independently prognostic. The transferable contribution
is therefore the checklist, but its calibration is weak and partly circular, and summing outcomes
does not separate the panel (ROC AUC 0.4). Honest negatives are a framing virtue, not a
field-level contribution: they concern the authors' own score, and both positive and negative
findings share the construction-selection step. Novelty is unestablished internally (no external
literature comparison was possible); that is an evaluation limit, not proof of absence.

**Intended audience.** Methods developers working on network/GRN entropy and graph-spectral
descriptors, and computational cancer biologists; narrower than Bioinformatics' general
readership.

**Strengths.** Exceptional transparency about negatives; a serious control suite with
multiplicity disclosure; disclosed researcher degrees of freedom and self-correction; strong
reproducibility; the four question families are the right ones and Table 2's format is a
sensible template.

**Major Concerns**
- **R2-M1 — Descriptor novelty asserted rather than established.** The entropy machinery comes
  from [13-15]; candidate new elements (expression-weighted edges, sign handling, CollecTRI prior)
  are not shown to be new; the only comparison to another network entropy is a substituted-
  scaffold re-implementation (R2-M4), and against scalar baselines the score loses. The
  differentiator "interpretability of a curated prior" is legitimate but thin.
- **R2-M2 (Blocking) — The checklist cannot yet support "reusable evaluation guidance".** Only
  Tests 1 and 3 carry numeric rules (provisional); no rule exists for reconciling disagreeing
  outcomes (summing gives ROC AUC 0.4). The two positive calibration members are canonical
  breast-cancer biology tested in the same arena used to label them (near-circular); five
  negatives are trivially expected null; with two positives the exact-binomial bounds are
  0.16/0.48. The panel consists of scalar signatures, so Tests 1-2 never exercise the checklist
  on its target class. Directional uniformity (286/286 vs 270/286) is undercut by SI-N14a (8% of
  degree-preserving nulls also reach 286/286).
- **R2-M3 — The defining construction was chosen after inspecting the headline association.**
  The normalized Laplacian eliminates the drug association; the z-clip threshold moves the median
  monotonically; the earlier reduced construction reversed the GSE25066 direction; 239-gene
  membership defines the score and association strength tracks TF-set size. "Passes topology-null
  and confounding tests" is therefore conditional on the chosen construction; the abstract and
  Introduction do not carry that caveat.
- **R2-M4 — The only head-to-head against an established network entropy is not that method, and
  the census conflates construction with graph.** The signaling-entropy benchmark is a
  correlation-scaffold re-implementation (no STRING scaffold); the census mixes NetITH's 239-gene
  CollecTRI graph with descriptors on an 800-gene correlation scaffold, confounding formula with
  graph source, gene-set size and normalization - serious because the score is highly
  construction-sensitive.

**Minor comments (R2).** 6 items: "von Neumann entropy" vs the SI's clipped-spectral caveat (the
abstract's "von Neumann analogue" is the honest form); the 239-gene focused-set rule undocumented
and possibly association-driven; "no single gene or small panel reconstructs it" should say
"out-of-sample"; internal process labels ("review-batch-A item 12", "four-team round-4
gatekeeper") in SI-N14; "seven-member gold-standard panel" oversells a two-positive/eight-member
control panel and the post-hoc Buffa hypoxia exclusion needs justification; the cover letter
implies four validated decision rules although two tests have no validated gate.

**Five-axis assessment.** Originality 2/5; Scientific importance 2/5; Evidence quality/technical
soundness 3/5; Honesty/framing 4/5; Title/abstract/Introduction alignment 3/5.

**Recommendation posture.** Internal major revision contingent on re-scoping: (a) establish
descriptor novelty against existing sample-specific network entropies with the construction held
out and a non-circular/class-relevant checklist calibration, or de-scope guidance to "an audit
list illustrated on one score"; or (b) re-purpose as a methods/cautionary contribution supported
by a broader descriptor panel. Not supportable as currently framed for an Original Paper.

---

## 4. Reviewer 3 — interdisciplinary readership and readability (full report: `R3_report.md`, 1,588 words)

**Overall assessment.** Limits: figures not visible (legends only), repository/code/Supplementary
Data not inspected, no browsing. The scientific posture is disciplined and the negative results
are content. The failure is at the entry: two blocking concerns - no operational meaning for the
descriptor, and entry sections that presume a spectral-graph vocabulary the paper never supplies.
Neither needs new analysis; a revision could make this a useful Methods contribution, but the
manuscript cannot be supported in this form.

**Intended audience.** Currently readable by network/spectral specialists and cancer
pharmacogenomics readers; it excludes general bioinformaticians and most wet-lab readers. NetITH,
GDSC and CollecTRI are never expanded anywhere in MS or SI.

**Strengths.** Negative/bounded results at full size; exemplary construction transparency
(post hoc Laplacian disclosure; SI-N18 clipping disclosure); checklist provisionality is
unambiguous (hedges; exact-binomial bounds); good Results signposting; Table 2 is a real
instrument; legends content-rich, all 15 SI figure pointers resolve.

**Major Concerns**
- **R3-M1 (Blocking) — The descriptor is defined only mathematically and never given an operational
  biological meaning.** No sentence says what high/low means biologically (regulatory influence
  spread vs concentrated), "effective dimensionality" is never cashed out, there is no magnitude
  anchor (maximum attainable entropy not given), the disjoint GDSC (5.05-6.73) and TCGA
  (1.71-3.63) ranges are explained only as a "~1.9-fold scale difference", and D, A and the sign w
  are undefined in the main text. Resolution: 3-5 plain sentences, a maximum-value anchor, one
  worked high-vs-low contrast.
- **R3-M2 (Blocking) — Abstract and Introduction exclude the intended readership.** The abstract
  is a statistics ledger with undefined acronyms (von Neumann, Laplacian, CollecTRI, GDSC,
  ln(IC50), dR2, HR, OR, pCR, PRISM); the accessible claim sits in a subordinate clause. The
  Introduction's second paragraph is one ~60-word sentence of constructs; the section cites
  nothing and names no prior descriptor. Resolution: three plain sentences (question; what was
  built, in one metaphor; finding and meaning), definitions at first use, two named prior scores.
- **R3-M3 — Nomenclature inconsistent/partly undefined.** NetITH is never expanded; suffix system
  (NetITH_E/bulk/coexpr/cell) exists only in SI Table 27; "NetITH_E" and "the five related
  constructions" are used without enumeration; "normalization" covers three operations; the
  Introduction's "von Neumann entropy" conflicts with SI-N18's "not a von Neumann entropy in the
  strict density-matrix sense". Resolution: a four-line nomenclature box.
- **R3-M4 — The checklist is tabulated but not yet transferable outside the authors' arena.** Every
  test is instantiated as a GDSC drug-panel statistic or a GSE25066 pCR odds ratio; Test 1 carries
  two null designs with two reference means in adjacent sentences. Resolution: 100-150 words on
  instantiating each test and one canonical null.
- **R3-M5 — Results density; the central caveat is never explained operationally.** ln(IC50) vs AUC,
  why proliferation inflates IC50-based associations and why PRISM belongs to the "AUC family" are
  unglossed; several passages carry 6-10 statistics. Resolution: one plain "what this means"
  sentence per subsection and a three-line IC50-vs-AUC primer.

**Minor comments (R3).** 11 items, including: legends assume Methods (RE/FE, CR/PR, ZIP, ERI, ITH
undefined); GSE25066 first mention lacks disease/regimen/endpoint; undefined coinages
("statistical-hardening", "LiNGAM-ordering and instrumental-variable analyses", "decoupleR-family
estimators"); no SI abbreviation glossary; Code Map lacks a test->script->output map; the
H/log2n claim is not locatable; the "self-contained" SI claim contradicts repository-relative
table pointers; SI packaging (Contents order, SI-N21 under SI Discussion, Table 27 before
Tables 1-26, Fig S4 caption after image); 900 vs 6,834 cell-count relation unexplained; abstract
mixes direction and significance counts; cover letter largely helps but presents 31,777 cells and
spatial data as core rather than secondary/exploratory.

**Five-axis assessment.** Broad-readership comprehension 2/5; operational/biological meaning 2/5;
display items/legends 4/5 (textual; rendering not assessable); checklist reusability 4/5;
terminology consistency and SI navigability 3/5.

**Recommendation posture.** Internal major revision at the exposition/accessibility level.
R3-M1/M2 blocking; R3-M3-M5 fixable by restructuring and glosses, not new analysis.


---

## 5. Cross-review synthesis

### 5.1 Consensus strengths (raised independently by >=2 reviewers)
- **Full-size reporting of negative and bounded results** (R1, R2, R3): PRISM 0/1,482, AUC
  collapse, DrugComb p=0.75, GSE25066 null, frozen-coefficient transfer rho=-0.06 and the
  unreplicated single-cell result are all in the abstract/Results, not the appendix.
- **Construction transparency** (R1, R2, R3): the post hoc Laplacian choice, clipped-spectrum
  mass (epsilon up to 18.26%; SI-N18), superseded analyses and the corrected JUN comparison are
  disclosed rather than buried.
- **Above-average controls and reproducibility** (R1, R2): rewired/permutation/amplitude nulls,
  five purity estimates, depth proxy, random TF subsets, z-clip sensitivity, Python/R agreement
  (rho=0.999999), seeds and checksums.
- **Table 2 is the right instrument** (R1, R2, R3): the estimand/design/decision/status format is
  reusable, and the provisional status is explicit (exact-binomial bounds 0.16/0.48).
- **Legends and SI traceability are strong** (R1, R3): all 15 SI figure pointers resolve.

### 5.2 Consensus blocking concerns (>=2 independent reports, at least one blocking)
- **S-B1 The checklist cannot yet support the "reusable evaluation guidance" claim** (R2-M2
  blocking; R1-M4 "empirical support not established"; R3-M4 concurs that it is not transferable
  outside the arena). Only Tests 1 and 3 carry numeric rules; no rule reconciles disagreements
  (summed tests give ROC AUC 0.4); the seven-member calibration scores literature-expected
  directions within the same breast-cancer cohort rather than exercising frozen-parameter
  transfer; positives are canonical breast-cancer biology and the two-positive exact-binomial
  bounds are 0.16/0.48. This is the paper's declared transferable contribution.
- **S-B2 The primary construction was selected on the headline association** (R1-M1 blocking;
  R2-M3 major). The normalized Laplacian gives rho=-0.127/4-of-286, the adopted form +0.232; the
  z-clip parameter moves the median monotonically; "passes topology-null and confounding tests" is
  conditional on the chosen construction, and no selection-adjusted inference is reported. Both
  reviewers note that disclosure is exemplary but does not correct the inference.

### 5.3 Other consensus major concerns
- **S-M3 Construct/estimand proliferation** (R1-M2; R3-M3/M5): NetITH_E (a Shannon construction)
  carries the single-cell signal while the text attributes it to NetITH; five related
  constructions are examined without enumeration; "von Neumann entropy" (Introduction) conflicts
  with SI-N18's "not a von Neumann entropy in the strict density-matrix sense".
- **S-M4 Null-model mislabelling and inequality** (R1-M6; R3-M4): the "topology null" is a joint
  topology+sign null; the amplitude-equalized control preserves rank ordering (scale-free, not
  amplitude-free); the census uses 1,000 rewires for NetITH but 50 for comparators; Test 1 has two
  null designs with reference means 0.127 and 0.140.
- **S-M5 Benchmark and census confounds** (R2-M4; R1 related): the only head-to-head against
  signaling entropy uses a substituted correlation-scaffold implementation, and the census mixes
  NetITH's 239-gene CollecTRI graph with descriptors on an 800-gene correlation scaffold.
- **S-M6 The MAD taxonomy and directional-uniformity claim conflict** (R1-m4; R2-M2(iv)): Fig. 3G
  says NetITH and "expression MAD (benchmark definition)" are "both 100% directional", while the
  text's differentiator is 286/286 vs 270/286 (focused MAD) and 264/272/277 appear for different MAD
  variants; SI-N14a itself reports that 8% of degree-preserving null networks also reach 286/286
  (verified: "8% of null networks reach 286/286" in SI-N14a).
- **S-M7 Abstract/Introduction do not carry the construction caveat or the key definitions**
  (R2-M3, R3-M2; R2-m1): the abstract says NetITH "passes topology-null and confounding tests"
  without "under the adopted construction"; the Introduction cites nothing and names no prior
  descriptor; GDSC, CollecTRI and NetITH are never expanded anywhere in MS/SI.
- **S-M8 Availability and the "reusable" framing are slightly over-promised** (R1-m6; R2-m6;
  R3-m11): Zenodo DOI/archived inputs are still deferred; the cover letter implies four validated
  decision rules (two tests have no validated gate), and it presents 31,777 single cells and
  spatial data as core items without flagging them secondary/exploratory.

### 5.4 Where reviewer emphases differ
- R1 is the harshest on inference (technical soundness 2/5) and prescribes re-analysis
  (selection-aware nulls, adjusted effect sizes, fixed replication sets).
- R2 is the harshest on originality/importance (2/5 and 2/5) and prescribes re-scoping: either
  establish novelty against existing network entropies with held-out construction and
  non-circular calibration, or demote the deliverable to "an audit list illustrated on one score";
  alternatively re-purpose the paper as a methods/cautionary contribution.
- R3 accepts the scientific posture (no evidence/integrity concern) but blocks on accessibility:
  operational meaning for the descriptor and plain-language Abstract/Introduction. Its rescue is
  a rewrite, not new analysis.
- All three converge on **major revision**, but their blockers are different; satisfying only one
  axis would not satisfy the others. The practical order is: (i) fix packaging/definitions; (ii)
  decide the paper's claim (descriptor novelty vs checklist vs cautionary methods); (iii) align
  the evidence and the claims.

### 5.5 Forensic consistency findings (editorial pass; not fed back to reviewers)

Full detail in `FORENSIC_AUDIT.md`. Summary:

**Confirmed defects the package must fix before submission**
- **F1 (references):** the Introduction contains **no citations**, and 11 of 58 references are
  cited nowhere in MS+SI (refs 1, 3, 4, 5, 6, 8, 9, 10, 11, 52, 53): citation closure is
  incomplete. This independently supports R3-M2's "the section cites nothing".
- **F2 (length):** Introduction 272 + Results 2,547 + Discussion 1,796 + Methods summary 449 =
  **5,064 words**, slightly above the journal's approximate ~5,000-word guidance; the cover letter
  says "under the journal's ~5,000-word guidance". Trim ~100 words or reword the letter.
- **F3 (SI citation):** Supplementary Figs S2 and S10 are not cited in the main text (SI-only
  citations); add one main-text pointer each.
- **F4 (data citations):** no [dataset] reference entries despite the Data Availability list;
  OUP data-citation formatting is still pending (acceptable for format-free initial submission
  but must be done at acceptance).
- **F5 (software DOI):** the code Zenodo DOI is deferred; reviewers can use the archive, but the
  journal's "archive at a stable repository, URL in the abstract availability" requirement is only
  partially met.

**Verified passes:** verify_consistency 23/23; verify_r_figures 19/19; canonical PDFs 20/43/2
pages, justified, zero missing glyphs, zero overfull boxes; all four main figures' panels are
legended and cited; Table 1/Table 2 defined and cited; SI-M1-M4, SI-N1-N21, SI-D1-D3 resolve;
Equation 1 displayed in SI-M4 and cited; author order/ORCIDs/grants/emails consistent across MS,
SI, cover letter and biosketch file; data availability statement; code URL/tag; AI disclosure;
seeds.

**Verified reviewer claims and remaining evaluation limits.**
- Verified against the frozen SI: the 8%-of-null-networks-reaching-286/286 statement (SI-N14a);
  the two Test-1 null designs with reference means 0.127 and 0.140; the unequal null budgets
  (1,000 vs 50 draws); the single-cell NetITH_E definition (Shannon construction on the 266-gene
  network, 511 edges); the compendium constituent list including Tirosh and Jerby-Arnon; the
  calibration panel scoring literature-expected directions within GSE25066; the "gold-standard
  panel" wording; and the availability text (Zenodo DOI deferred). The Introduction has no
  citations and GDSC/CollecTRI/NetITH are never expanded (editor audit F1; verified).
- Not resolvable from the frozen text (evaluation limits, not defects): the exact null used for
  the single-cell p=0.017 (a permutation p and a bootstrap CI are both quoted but their
  correspondence is not stated; the CI width is hard to reconcile with p=0.017, so the text needs
  clarification rather than being arithmetically proven wrong); the per-system H/log2n values
  (the claim exists in SI-M4; the values live in Supplementary Data); figure-content claims
  (figures not visible); the "Fig. S4 caption follows its image" packaging item (image-before-
  caption is conventional; the earlier real defect was unrelated text between image and caption,
  which is fixed); and novelty relative to the external literature (no browsing).

### 5.6 Journal compliance pass (retrieved OUP Bioinformatics guidelines, 2025 snapshots)

| Requirement | Status | Note |
|---|---|---|
| Format-free initial submission | PASS | formatting/reference style conversion deferred to acceptance |
| Original Paper length ~5,000 words excl. figures (>20% over may be returned) | **RISK (minor)** | 5,064 words incl. Methods summary (+1.3%); trim or reword the cover letter |
| Valid article category | PASS | Original Paper (authorship/ORCID/funding pages updated) |
| Machine-learning reporting | PARTIAL | a "Statistical analysis and machine-learning reporting" paragraph exists in the Methods summary (training/CV/independent-test/limitations); not a standalone subsection; ML is used only for negative controls |
| Data availability statement | PASS | with accessions/identifiers |
| [dataset] data citations in reference list | GAP | to be added at formatting stage |
| Software archived at stable repository, URL in abstract availability | GAP | GitHub tag + reviewer archive; Zenodo DOI pending |
| AI/LLM disclosure in cover letter and Methods/Acknowledgements | PASS | present in both, acceptable uses |
| ORCID for submitting author | PASS | all seven ORCIDs given |
| SI as a single final-form file | PASS | single SI file with embedded figures |
| Abstract structure | PASS (style) | five-part structured abstract; exact limit not retrievable (218 words) |
| Line numbers for review | PASS | lineno enabled in the canonical build |
| Reference style | NOT ASSESSABLE | author-year conversion required at acceptance; live guideline page blocked |

### 5.7 Minor revision checklist (aggregated, deduplicated)
**Text and framing**
1. Add 2-3 plain sentences explaining what high/low NetITH means biologically, a maximum-entropy
   anchor and one worked high-vs-low example (R3-M1).
2. Rewrite the abstract with a plain finding sentence and no undefined acronyms; expand NetITH,
   GDSC and CollecTRI at first use; name two prior descriptors in the Introduction and add the
   missing citations (R3-M2; F1).
3. Add "under the adopted construction" to the abstract/Introduction claims; move the
   construction-selection caveat from Results-only to the abstract-level framing (R2-M3).
4. Add a four-line nomenclature box (NetITH, NetITH_bulk/coexpr/cell/E, the five related
   constructions) and reconcile "von Neumann entropy" vs "clipped spectral entropy" (R1-M2,
   R2-m1, R3-M3).
5. Rename "gold-standard panel" to "control panel"; remove internal process labels ("review-batch-A
   item 12", "four-team round-4 gatekeeper") (R2-m4/m5).
6. Cover letter: replace "decision rule and status of each test" with "two provisional screening
   rules, two diagnostics"; flag single-cell/spatial as secondary/exploratory (R2-m6, R3-m11).

**Analysis and reporting**
7. Pre-specify or hold out the construction; report selection-adjusted nulls/p-values, adjusted
   effect sizes (lineage/mixed model) and drug-class-level FDR (R1-M1, R1-M5, R2-M3).
8. Correct the single-cell attribution to NetITH_E and either drop or properly label the
   "one pre-specified test" claim; reconcile d/CI/p (R1-M2).
9. Exclude compendium constituents from "independent replication" (GSE72056, GSE115978) and state
   the overlap (R1-M3).
10. Recalibrate or de-scope the checklist: exercise Test 4 with frozen parameters; enlarge the
    positive arm or demote "guidance" to "audit list illustrated on one score"; equalize null
    budgets; relabel Test 1 as a joint topology+sign null (R1-M4, R2-M2, R2-M4).
11. State frequency/distribution for Tr(L) and the degenerate-network rule; report the rank-based
    null as scale-free rather than amplitude-free; remove or relabel the tautological
    expression-permutation control; soften "robustly" (R1-M1, R1-M6).
12. Add a variant table for all MAD/ITH definitions and reconcile 264/272/277 and the 286/286 vs
    270/286 claim (R1-m4, R2-M2(iv)).

**Packaging/compliance**
13. Cite Supplementary Figs S2 and S10 in the main text (F3).
14. Trim ~100 words or reword the cover letter's length sentence (F2).
15. Deposit the data and code (Zenodo DOI) and convert data citations to [dataset] entries at
    formatting (F4/F5, R1-m6).
16. Fix SI packaging: Contents order (Methods before Notes), move SI-N21 out of SI Discussion, put
    Tables 1-26 before Table 27, Fig S4 caption order; add an abbreviation glossary and a
    test->script->output map (R3-m4/m5/m7/m8).
17. Add a plain-IC50-vs-AUC primer and one "what this means" sentence per Results subsection
    (R3-M5); fix the 900-vs-6,834 cell-count relation and the abstract's mixed direction/significance
    counts (R3-m9/m10); disclose adjusted OS for IMvigor or reword (R1-m1); relabel TCGA "untreated
    course" (R1-m2); use patient-level tests or drop cell-level p-values (R1-m3).

### 5.8 Significance readout
The manuscript's **honest characterization of a bounded descriptor and the negative results** is
its most credible content, and all three reviewers value it. But as an Original Paper it does not
yet make the case: the descriptor has no demonstrated advantage over simple baselines, its
headline association is construction-conditional, and the declared transferable contribution (the
checklist) is not validated for the class it is meant to govern. The exposition also fails the
journal's broad readership before the science can be assessed. Two viable shapes exist:
(a) keep the descriptor but re-scope the claim to a demonstrated audit list illustrated on one
score, with a non-circular calibration and fixed construction; or (b) re-purpose as a
methods/cautionary contribution about construction-dependence and transfer tests, supported by a
broader descriptor panel.

### 5.9 Most important issues (priority order)
1. **Decide the paper's claim**: descriptor characterization + illustrated audit list, or
   cautionary methods paper (R2 rescue route; R1/R3 compatible).
2. **Fix selection-dependent inference** for the headline association or explicitly qualify every
   headline claim as conditional on the adopted construction (S-B2).
3. **Recalibrate or de-scope the checklist**; the current calibration cannot support "reusable
   guidance" (S-B1).
4. **Make the descriptor operational and the abstract readable**, and add the missing
   Introduction citations/definitions (R3 blockers; F1).
5. **Correct the single-cell attribution and replication non-independence** (R1-M2/M3).
6. **Fix the five forensic packaging defects** (F1-F5) and the compliance gaps (word count,
   [dataset], DOI).

---

## 6. Risk / unsupported claims

- **"Passes topology-null and confounding tests"** is conditional on an outcome-selected
  construction; it is not supported as an intrinsic property of the descriptor (R1-M1, R2-M3).
- **"The von Neumann entropy of a sample-specific signed Laplacian"** is not supported strictly:
  the SI itself says it is a clipped spectral entropy on a near-normalized spectrum
  (SI-N18); the abstract's "von Neumann analogue" is the honest form (R2-m1).
- **"Reusable evaluation guidance" / "reporting standard"** is not supported: two of four tests
  have no validated gate, the calibration is two-positive and arena-specific, and summed outcomes
  do not separate the panel (R2-M2; CL wording R2-m6).
- **"Independent replication"/"no independent cohort reproduced"** is not supported where the
  "independent" cohorts are constituent datasets of the discovery compendium (R1-M3).
- **"One pre-specified test"** for the single-cell result is contradicted by the five
  constructions examined on the same comparison; the outcome statistic is NetITH_E, not NetITH
  (R1-M2).
- **"286/286 directional uniformity"** as a differentiator over MAD is undercut by the null
  comparison reported in SI-N14a (claim unverified in the frozen text; R2-M2) and by the
  MAD-variant taxonomy (R1-m4).
- **"No single gene or small panel reconstructs it"** overstates the evidence: JUN-only R2=0.28 and
  a 4-TF in-sample R2=0.71 exist; the correct claim is out-of-sample/non-transferable
  reconstruction (R2-m3).
- **"Gold-standard panel"** overstates a two-positive/five-negative panel (R2-m5); the
  exact-binomial bounds (0.16/0.48) are the appropriate support.
- **"Seven-member calibration validated the checklist"** is not supported; it re-detects known
  breast-cancer biology and does not implement Test 4 (R1-M4, R2-M2).
- **Cover letter "decision rule and status of each test"** implies four validated rules; two are
  diagnostics without validated gates (R2-m6).
- **Availability claims** ("will be deposited", "will additionally be archived", quoted 403 for
  the PRISM matrix) are promises/limits, not current availability (R1-m6; F4/F5).

---

## 7. Package inventory
- `REVIEW_PACKAGE.md` (this file)
- `R1_report.md`, `R2_report.md`, `R3_report.md` (frozen, checksummed in `REPORTS_SHA256.txt`)
- `MS_snapshot.md`, `SI_snapshot.md`, `CL_snapshot.md` (`INPUT_SHA256.txt`)
- `FORENSIC_AUDIT.md`, `FORENSIC_COUNTS.json`
- `GUIDELINE_NOTES.md`, `oup_guidelines_raw.html` (retrieval record)
- `READINESS_NOTE.md` (prior readiness report for context)
