# Final report (main-agent adjudication) — BioHex independent consistency audit, round 1

- Run: `20261128-212249-independent-Task-Independent-final-consist`; mode independent; 5/6 seats answered; `intl-nvidia` absent (OpenRouter SSL `UNEXPECTED_EOF`; no tokens charged, recorded as absent in metadata/costs).
- Cost: USD 0.7606, 534,584 tokens. Archive: task.md, context/ (7 files, SHA256 in metadata.json), prompts/, answers/, raw/, transcript.md, costs.json.
- Scope: pre-fix revision package (main text, SI, cover letter) against the pre-trim main text and a 21-item defect list.

## Seat verdicts
| Seat | Verdict |
|---|---|
| cn-deepseek (leader) | CONSISTENT WITH MINOR NOTES |
| cn-glm | INCONSISTENT |
| cn-kimi | INCONSISTENT |
| intl-mistral | INCONSISTENT |
| intl-xai | INCONSISTENT |
| intl-nvidia | absent |

**Majority: INCONSISTENT.** The package was not yet internally consistent before the fixes below.

## Consensus defects confirmed by the main agent against the files
1. SI-M4 (the moved Methods text) reintroduces pre-fix defects: GDSC expression labelled "RNA-seq" although the matrix is Affymetrix CEL; the stale "4–7-bit dynamic range / near-constant normalized entropy" rationale; compendium "9 cancer types with outcome annotation" vs "seven outcome-annotated" in the main text. (5/5 seats; confirmed.)
2. Main-text end matter still said "Supplementary Tables S1–S28 ... SI-M1–SI-M3" while the package has S1–S27 and SI-M1–M4. (5/5 seats; confirmed.)
3. The NetITH–signaling-entropy head-to-head was altered: Results said 0.217 vs 0.158 on 507 shared lines (paired Wilcoxon p=1.3e-31; permutation p=0.001), while SI-N16 said "versus 0.232". Source data `results/control/sr_head_to_head.json` confirms 0.217; both p-values had been dropped from the text. (4/5 seats; confirmed.)
4. Two Results bullets were lost during compression ("Topology contribution and benchmark standing" with Fig. 3f/3g citations and the MAD-800=277 clarification; "No single TF carries the drug association"), leaving "four groups of evidence" supported by only three bullets and Fig. 3f/3g uncited. (3/5 seats; confirmed.)
5. Equation 1 was cited but never displayed as a numbered equation. (3/5 seats; confirmed.)
6. Missing pre-trim numbers: SVD entropy error <=0.022 bits, JUN edge-contribution Pearson r=-0.53, census MAD-800 FDR count 277. (2–3/5 seats; confirmed absent.)
7. Abstract/positioning residuals: "fails a external-system" grammar; "von Neumann entropy" without the clipped-spectral-entropy caveat; 9,702+737 not summing to 11,069; Zenodo-DOI sentence in the abstract; Test 2 verdict ("only partially satisfies" vs "fails") and Test 4 estimand (frozen parameters vs recomputed GSE25066 ORs) inconsistent across abstract/Table 2/SI-N20/SI-N21. (2–3/5 seats; confirmed.)
8. Discussion sentence "trends protective ... and the neoadjuvant cohort" contradicted the same section's GSE25066 null (OR=0.86, p=0.29). (1 seat; confirmed against text.)
9. Pointer/number defects: Methods summary pointed NER/LiNGAM/IV to SI-N7/SI-N9/SI-D1 (NER is SI-N10; LiNGAM/IV are SI-N2); Fig. S6C cited "Fig. 1d" for the amplitude-matched null (actually Fig. S4D); Supplementary Table 7 inventory said "413 edges" while the table has 656; Fig. S8's 17,931-gene universe vs 18,435 elsewhere; SI-N20/N21 residual "protocol" terminology; SI-D2 "~2-fold" vs "~1.9-fold". (1–2 seats; confirmed by source files.)

## Minority / rejected claims
- cn-kimi's claim that the main text still contains "99.7% of drugs": **rejected** — the current file contains 98.9%/(283/286); the pre-trim value was corrected earlier.
- cn-deepseek's "20/21 defects fixed, only minor notes" understates the SI-M4 regressions and the lost bullets (they were found by three other seats and confirmed here).
- intl-mistral's answer was truncated in the archive (transcript) but the stored full answer file and its verdict agree on the major items.

## Action taken (after this run)
All confirmed defects above were fixed in the manuscript/SI/cover letter (see the round-2 context `ROUND2_FINDINGS.md` and the commits); a second independent BioHex round was run on the fixed package to confirm consistency.

## Unresolved / user-dependent
- intl-nvidia (Nemotron 3.5 Super) could not be reached in either attempted call (SSL EOF) — recorded as absent; no model-output fabrication.
- Zenodo DOI deposit remains a user action; the text now defers it honestly to the formatting stage and lists accessions.
- OUP structured-abstract length limit was not retrievable from the archived guidelines; the abstract is now 215 words.
