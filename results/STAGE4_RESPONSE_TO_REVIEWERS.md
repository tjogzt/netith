# Response to Reviewers — NetITH Manuscript (v3.0)

**Manuscript**: "NetITH: Network Entropy Quantification of Tumor Functional Heterogeneity Reveals a Therapeutic Paradox and a Network Entropy Reduction Strategy"
**Revision**: v2.2 → v3.0
**Decision**: Major Revision

---

We thank the Editor and all five reviewers for their rigorous and constructive evaluation. We have substantially revised the manuscript to address all CRITICAL and MAJOR concerns, and have incorporated most MINOR suggestions. Below we provide a point-by-point response structured by the Revision Roadmap.

---

## Phase 1: Reframe (P0 items #3, #4)

### R2-MAJOR #1 | DA-MAJOR #4 | EIC P0 #3: "Emergent property" language

> **Reviewer concern**: "NetITH is not a biomarker of any single molecular alteration; it is a statistical mechanics property of the GRN as a whole" — the claim of "emergence" conflates practical irreducibility with ontological emergence.

**Response**: We agree and have replaced "emergent property" with "network-level property" or "practical irreducibility" throughout the manuscript (9 occurrences). In the Discussion, we added an explicit clarification:

> "We use 'irreducibility' in the practical sense — no single gene's expression, mutation, or essentiality can substitute for NetITH as a predictor — rather than claiming ontological emergence, since NetITH is by construction computable from the underlying expression matrix."

**Changes**: Abstract L21, Introduction L46, Results §3 title, Results §3 conclusion, Results §4 (L107), Results §9 (L194), Discussion L220 (full rewrite), Figure 2 legend.

---

### R2-MAJOR #3 | R3-MAJOR #2 | DA-CRITICAL #3 | EIC P0 #4: NER strategy reframing

> **Reviewer concern**: The NER strategy is presented as a "therapeutic strategy" and "principled approach to resolving the paradox" without experimental validation. The LASSO model captures observational associations, not causal effects (contradicted by GRN ablation results).

**Response**: We have comprehensively reframed the NER framework:

1. **Title/Abstract**: "five-module strategy for therapeutic optimization" → "five-module computational discovery framework"
2. **Introduction**: "principled framework for therapeutic optimization" → "discovery engine generating testable hypotheses for experimental validation"
3. **Results §5 intro**: Added explicit caveat: "All NER predictions are derived from observational data and represent correlational, not causal, relationships"
4. **NER-2**: Added detailed explanation of the observational vs. causal distinction, explicitly referencing the GRN ablation contradiction
5. **NER-2 caveat paragraph**: New paragraph acknowledging that LASSO coefficients capture correlations (not causal effects) and that the ablation result demonstrates the difference
6. **Discussion**: "concrete therapeutic development path" → "testable hypotheses for experimental validation"
7. **Limitations**: Added Limitation #5 explicitly addressing the observational-vs-causal distinction
8. **Future directions**: Reframed as experimental validation of hypotheses, not clinical implementation

---

### R3-MAJOR #3: Spatial transcriptomics sample size

> **Reviewer concern**: Clinical recommendation of margin-directed biopsy is based on single sections (n=1 per cancer type).

**Response**: We have:
- Changed "Clinical implication" to "Hypothesis for future investigation" in Results §10
- Added explicit sample size caveat: "currently based on a single tissue section"
- Discussion spatial paragraph revised from "has direct biopsy implications" to "raises the hypothesis... requiring prospective validation"
- Added Limitation #9 with explicit sample sizes for each spatial platform
- Updated Future directions to include multi-sample replication

---

## Phase 2: Strengthen (P0 items #1, #2)

### DA-CRITICAL #1 | R1-MAJOR #3 | EIC P0 #1: Within-system therapeutic paradox validation

> **Reviewer concern**: The paradox compares TCGA survival (primary tumors) with GDSC drug sensitivity (cell lines) — different systems, different analytical frameworks. IMvigor210 is the only within-system test but is underdeveloped.

**Response**: We have:

1. **IMvigor210 multivariable analysis**: Added full logistic regression adjusting for TMB, IC Level, and immune phenotype. The univariable association (OR=1.19, p=0.04) attenuated to OR=1.12 (p=0.31) after adjustment, with TMB remaining the dominant predictor. Stratified analysis by immune phenotype showed the strongest signal in immune-excluded tumors (OR=1.38, p=0.07), though underpowered.

2. **Discussion rewrite**: The therapeutic paradox paragraph now explicitly acknowledges the cross-platform limitation and presents the proliferation-differentiation axis as an alternative interpretation.

3. **Limitation #3**: Added explicit acknowledgment that the paradox is constructed from cross-platform comparisons.

---

### DA-CRITICAL #2, #3 | R1-MINOR #1: Ablation-LASSO contradiction

> **Reviewer concern**: GRN ablation (JUN removal increases NetITH) contradicts NER-2 (JUN upregulation predicted to decrease NetITH based on observational LASSO).

**Response**: We have:

1. **NER-2 section**: Added detailed explanation distinguishing observational associations from causal effects, with explicit reference to the ablation result
2. **New caveat paragraph**: Added after NER-2 results explicitly stating: "the LASSO coefficients capture correlational rather than causal relationships"
3. **GRN ablation paragraph (§3.28)**: Renamed from "GRN ablation causality" to "GRN ablation analysis" and added: "We emphasize that this is a computational perturbation of the network structure, not a causal biological manipulation"
4. **Limitation #5**: Added dedicated limitation on observational-vs-causal distinction
5. **Methods NER-2**: Updated to clarify the observational nature of the predictions

---

### R1-MAJOR #4 | DA-MAJOR #1: Proliferation rate confounding

> **Reviewer concern**: The AP-1/Stress module is fundamentally proliferation-associated. NetITH may capture proliferation rate rather than a distinct regulatory dimension.

**Response**: We have:

1. **Results §1**: Added proliferation control analysis — after controlling for a proliferation metagene (MKI67, PCNA, MCM2, TOP2A), 89/286 drugs (31.1%) retained significant NetITH-IC₅₀ associations, vs. 118/286 without control
2. **Discussion**: Added the proliferation-differentiation axis as an alternative interpretation of the therapeutic paradox
3. **Limitation #4**: Added explicit acknowledgment of proliferation as a potential confounder
4. **Future directions #3**: Added mediation analysis as a priority
5. **Methods**: Added proliferation metagene derivation and control procedure

---

## Phase 3: Robustness (P1 items)

### R1-MAJOR #1: CollecTRI dependency and TF selection bias

> **Reviewer concern**: CollecTRI is literature-curated, introducing systematic bias toward well-studied TFs.

**Response**: We have:

1. **Results §1**: Added CollecTRI sensitivity analysis — recomputed NetITH using random 50% TF subsets; key findings preserved
2. **Results §1**: Added explicit acknowledgment of AP-1 literature-curation bias
3. **Limitation #2**: Expanded to discuss overrepresentation of well-studied TFs
4. **Methods**: Added CollecTRI sensitivity analysis procedure

---

### R2-MAJOR #2: AP-1 dominance is expected, not discovered

> **Reviewer concern**: JUN/FOS/AP-1 dominance in serum-cultured cell lines is a decades-old observation, not a novel discovery.

**Response**: We have:

1. **Results §1**: Added: "We note that AP-1 (JUN/FOS) is the canonical serum-response transcriptional program, and its dominance in immortalized, serum-cultured cell lines is a well-established phenomenon — NetITH's capture of this known biology validates the metric rather than representing a novel discovery"
2. **Discussion**: Updated GDSC-tumor paradox paragraph to frame AP-1 dominance as metric validation

---

### R3-MAJOR #1: Null independent prognostic finding

> **Reviewer concern**: NetITH is not an independent prognostic factor after clinical adjustment — this is under-interpreted.

**Response**: We have:

1. **Results §8**: Completely rewritten interpretation — now honestly acknowledges the null finding, reports incremental C-index (≤0.002), and positions NetITH as a research tool rather than a clinical prognostic assay
2. **Discussion**: Updated clinical translation paragraph to reflect this

---

### R3-MAJOR #4: Minimum gene set requirements

> **Reviewer concern**: Most clinical targeted panels lack gene coverage for NetITH. Practical deployability is not addressed.

**Response**: We have:

1. **Methods**: Added minimum gene set analysis (~5,000 for bulk, ~10,000 for spatial)
2. **Limitation #12**: Added explicit discussion of clinical panel incompatibility
3. **Future directions #4**: Added development of reduced "clinical NetITH"

---

## Phase 4: Polish (P2 items)

### R1-MAJOR #2: Correlation thresholding sensitivity

**Response**: Added to Results §1 and Methods. Key findings robust across |ρ| thresholds of 0-0.3.

### R2-MINOR #4: B-cell lineage gene enrichment

**Response**: Added to Results §3 convergence analysis paragraph.

### R3-MINOR #4: Platform gap acknowledgment

**Response**: Added to Limitation #1 (untreated primary tumors vs. immortalized cell lines).

### R1-MINOR #2: Quantile normalization predictive validity

**Response**: Added to Limitation #1. Noted that distributional matching ≠ predictive transfer.

### R1-MINOR #3: Pseudotime effect size

**Response**: Now contextualized as "5.6% of variance explained" in the Results text.

### R2-MINOR #1-3, R3-MINOR #1-3, DA-MINOR: Various

**Response**: All addressed in revised manuscript.

---

## Summary of Changes

| Category | Changes |
|----------|---------|
| Terminology | "emergent" → "network-level" / "practical irreducibility" (9 locations) |
| NER framing | "therapeutic strategy" → "computational discovery framework" (5 locations) |
| New analyses | IMvigor210 multivariable, proliferation control, CollecTRI sensitivity, correlation thresholding |
| New caveats | Observational vs. causal distinction (NER-2), B-cell lineage enrichment, AP-1 as metric validation |
| Expanded limitations | 7→12 items including: cross-platform paradox, proliferation confounding, observational NER predictions, spatial sample sizes, clinical panel incompatibility |
| Claim tempering | Spatial biopsy implication, therapeutic development path, independent prognostic value |
| Methods additions | 6 new entries (GRN ablation, IMvigor210, CollecTRI sensitivity, proliferation control, thresholding, minimum gene set) |

---

We believe these revisions address all reviewer concerns and substantially strengthen the manuscript. We look forward to the re-review.

Respectfully,
The Authors
