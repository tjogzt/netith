# Reviewer 3 Report

## Overall assessment

I read all three supplied snapshots but could not see figures (legends only) or inspect the repository, code, Supplementary Data files or journal guidelines, and did not browse; I assess exposition and internal consistency, not numerical correctness.

The scientific posture is disciplined: the descriptor is characterized against topology nulls, a same-gene scalar baseline, purity/depth confounders and an external system, and the negative or bounded results (scalar baseline 0.274 vs 0.232; PRISM 0/1,482; ΔR²=0.0019; DrugComb p=0.75) are content, not appendix; a post hoc construction choice is disclosed and an earlier ~40-fold claim withdrawn (Fig. 3h).

The failure is at the entry: two blocking concerns — no operational meaning for the descriptor (R3-M1) and entry sections presuming a spectral-graph vocabulary the paper never supplies (R3-M2). Neither needs new analysis; a revision could make this a useful Methods contribution, but I cannot support acceptance in this form.

## Intended audience

Currently readable by network/spectral-graph specialists, cancer pharmacogenomics readers and meta-analysis biostatisticians. It would exclude general bioinformaticians and genomics engineers and most wet-lab readers. NetITH, GDSC and CollecTRI are never expanded anywhere in MS or SI. The test is whether, after Abstract and Introduction, a reader can state what was measured, against what, with what conclusion; only the conclusion survives.

## Strengths

- Negative and bounded results are reported at full size, including the scalar-baseline and cross-screen failures.
- Construction transparency is exemplary (post hoc Laplacian choice disclosed; rewired, sign, amplitude and z-clip controls; SI-N18's 18.26% clipping disclosure).
- The checklist's provisional status is unambiguous (repeated hedges; exact-binomial bounds 0.16/0.48) — item (iv)'s second half is fully answered.
- Results signposting is good, and Table 2 is a real instrument (estimand, design, statistic, decision rule, status).
- Legends are content-rich; all 15 supplementary figure pointers resolve; claims discipline holds.

## Major Concerns

### R3-M1 — The descriptor is defined only mathematically and never given an operational biological meaning (Blocking: Yes)
Pointer: "NetITH is a clipped spectral entropy [13] of the non-normalized Laplacian [14] [15] … H = −Σ λ̃ᵢ log₂ λ̃ᵢ" (Results, "A Regulatory-Network Entropy Score"); "states of very different effective dimensionality" (Introduction).
No sentence says what a high or low value means biologically — whether regulatory influence is spread across many TF–target pairs or concentrated in a few dominant modes — or what a high-entropy tumour is hypothesized to be; "effective dimensionality" is never cashed out. There is no magnitude anchor (maximum attainable entropy is never given), and one formula yields disjoint GDSC (5.05–6.73) and TCGA (1.71–3.63) ranges explained only as a "~1.9-fold scale difference". D, A in "L = D − A" and the sign w are undefined in the main text, so "interpretability, not accuracy, is its contribution" is unsupported. Resolution: 3–5 sentences of plain gloss, a maximum-value anchor, and one worked high-versus-low contrast.

### R3-M2 — Abstract and Introduction exclude the intended readership (Blocking: Yes)
Pointer: Abstract: "We define NetITH, a clipped spectral entropy (von Neumann analogue) of a sample-specific Laplacian on a curated CollecTRI TF–target graph (239 nodes)"; Introduction ¶2.
The Abstract is a statistics ledger with no plain finding sentence: von Neumann, Laplacian, CollecTRI, GDSC (never expanded), ln(IC50), ΔR², HR, OR, pCR, PRISM and "scalar-dispersion baseline" are undefined, and the accessible claim ("not an intratumoural-heterogeneity biomarker") sits in a subordinate clause. Introduction ¶2 is one ~60-word sentence of constructs, and the section cites nothing: no prior descriptor is named, so novelty and "network-state score" cannot be calibrated. Resolution: three plain sentences (question; what was built, in one metaphor; finding and meaning), definitions at first use, and two named prior scores.

### R3-M3 — The descriptor-family nomenclature is inconsistent and partly undefined (Blocking: No)
Pointer: "patient-level NetITH_E" (Results, "Single-Cell and Spatial Resolution"); "NetITH_bulk … NetITH_coexpr … NetITH_cell … NetITH_E" (SI Table 27); "the von Neumann entropy of a sample-specific signed Laplacian" (Introduction) versus "not a von Neumann entropy in the strict density-matrix sense" (SI-N18).
NetITH is never expanded, though ITH denotes intratumoural heterogeneity elsewhere; the suffix system exists only in SI Table 27, and "NetITH_E" and "the five related constructions" are used in Results without definition or enumeration (SI-N11 lists Shannon, three vN variants, co-expression). "Normalization" covers three operations (Laplacian, trace, SI-M4's H/log₂n scaling), and descriptor/score/metric/signature interchange. Resolution: a four-line nomenclature box in Results, mirrored in SI.

### R3-M4 — The checklist is tabulated but not yet transferable outside the authors' arena (Blocking: No)
Pointer: Table 2, Test 1 ("Undirected double-edge swap with shuffled weights, 1,000 draws") versus Results, "A four-test evaluation checklist" ("the directed configuration-model design gives mean 0.127 … the canonical census design gives mean 0.140").
Table 2 is reusable and provisionality is explicit, so the core of item (iv) is met. Two gaps: every test is instantiated as a GDSC drug-panel statistic or a GSE25066 pCR odds ratio, so readers in other disease arenas have no worked mapping; and Test 1 carries two null designs with two reference means in adjacent sentences, so a reuser cannot tell which is required beyond the "canonical" label. No new experiments are needed: 100–150 words on instantiating each test and one canonical null would make the deliverable transferable.

### R3-M5 — Results density; the central caveat is never explained operationally (Blocking: No)
Pointer: "The association is readout- and assay-specific: it did not replicate in the PRISM Repurposing screen … absent for the AUC readout … consistent with the known proliferation-rate confounding of IC50 metrics [18]" (Results, "Context-Dependent Associations with Survival and Treatment Response").
The strongest positive result and the most important caveat both turn on pharmacology most genomics readers will not have: what ln(IC50) and AUC measure, why proliferation inflates IC50-based associations, and why PRISM's viability readout belongs to the "AUC family". ≈19 effective independent tests, "directional consistency" (286/286 vs 270/286) and a three-factor attribution are unglossed, and several passages carry 6–10 statistics (Construct Controls; the ~450-word single-cell paragraph). Resolution: one plain "what this means" sentence per subsection and a three-line IC50-versus-AUC primer.

## Minor Comments

- **R3-m1** (Figure legends; figures not visible, so rendering is not assessable): legends are complete on n, test and CI but assume Methods — RE/FE (Fig 2A), CR/PR (Fig 2D), ZIP (Fig 4D), ERI (Fig 4A) and ITH (Fig 3G) are undefined, and Fig 1A's legend is only the formula w·|z|·|z′|. Add a one-line "what this panel shows" per legend.
- **R3-m2** (Results, "Within-system chemotherapy validation (GSE25066)"): first mention gives an accession and n but no disease, regimen or endpoint; "the neoadjuvant cohort" is identified as breast cancer only later, and IMvigor210 (bladder, atezolizumab) and PRISM are unglossed.
- **R3-m3** (Online Methods; SI-N11; SI-N16): undefined coinages — "statistical-hardening analyses", "LiNGAM-ordering and instrumental-variable analyses", "decoupleR-family estimators".
- **R3-m4** (SI, throughout): no abbreviation glossary across 479 dense lines (DNE, SR, MAD, GR, ERI, DPT, DTP, DRFS, pCR, ZIP); extend SI p.1's convention sentence for "von Neumann entropy" to a full glossary.
- **R3-m5** (SI, "Code Map"): one paragraph pointing to the README, 82 modules and a Code Ocean capsule "to be provided at submission"; add a four-row test→script→output map.
- **R3-m6** (SI-M4, "NetITH Computation"): "Normalized entropy H/log₂n … is reported alongside raw H"; I could not locate such values — add a pointer or delete the claim.
- **R3-m7** (SI p.1): "self-contained: all … tables … are provided here" contradicts the repository-relative pointers to Tables 1–26.
- **R3-m8** (SI packaging): Contents lists Notes before Methods; SI-N21 sits under "SI Discussion"; Table 27 precedes Tables 1–26; Fig S4's caption follows its image.
- **R3-m9** (Results, "Single-Cell and Spatial Resolution"): "In 900 GSE131907 epithelial cells (… 6,834 cells after QC …)" leaves the 900-versus-6,834 relation unexplained (SI-N11: 900 is the pseudotime subset).
- **R3-m10** (Abstract): "(264/286 after lineage adjustment; 276 FDR<0.05)" mixes direction and significance counts; state what each counts.
- **R3-m11** (Cover Letter): largely helps — candid about negative results and provisionality, no overselling. Risks: 31,777 single cells and spatial data appear under "What we did" without being flagged secondary/exploratory; "matches the journal's Methods scope" is a fit claim I cannot verify.

## Technical failings roll-up (only if technically grounded)

Only textually verifiable consistency points, all minor-tier and none affecting a reported number: R3-m6–m10. No evidence or integrity concern is identified from the supplied material; the disclosed supersessions (Fig. 3h; SI-N11; SI-N17) are consistently described, and headline counts reconcile (9,702+737+≈630=11,069; 6,834+24,943=31,777). Packaging, not scientific.

## Five-axis assessment

| Axis | Rating | Basis |
|---|---|---|
| Broad-readership comprehension | 2/5 | Abstract/Introduction fail; Results partly recovers via signposting. |
| Operational/biological meaning of NetITH | 2/5 | Definition-only; no direction, magnitude or worked interpretation. |
| Display items and legends | 4/5 (textually; rendering not assessable) | Content-complete legends, but abbreviation- and gloss-poor. |
| Checklist reusability and provisionality | 4/5 | Table 2 reusable, provisionality explicit; arena-specific instantiation and doubled null limit transfer. |
| Terminology consistency and SI navigability | 3/5 | Nomenclature inconsistent (2/5); cross-references complete and SI traceable (4/5). |

## Recommendation posture (internal posture; not an editorial decision; no acceptance probability)

Posture: major revision at the exposition/accessibility level. R3-M1 and R3-M2 are blocking; R3-M3–M5 are substantial but fixable by restructuring and glosses, not new analysis. The scientific case as characterized is legible and potentially valuable once a non-specialist can enter it; a revision offering an operational definition, a plain-language Abstract/Introduction layer and consistent nomenclature would change my posture, and I would then assess checklist transferability and the figure programme (which I cannot see). This is an internal posture; no acceptance probability is implied, and I have not assessed journal scope or length compliance.
