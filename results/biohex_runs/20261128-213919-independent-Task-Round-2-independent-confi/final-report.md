# Final report (main-agent adjudication) — BioHex independent confirmation audit, round 2

- Run: `20261128-213919-independent-Task-Round-2-independent-confi`; mode independent; 5/6 seats answered; `cn-kimi` failed to return text (recorded absent; 0-token response, empty content); `intl-nvidia` answered this round (it had failed on TLS in round 1).
- Cost: USD 0.6926, 535,095 tokens.
- Scope: round-1 fixes (D1-D27) in MS/SI/CL, which were verified against the current files.

## Seat verdicts
| Seat | Verdict |
|---|---|
| cn-deepseek | CONSISTENT WITH MINOR NOTES |
| cn-glm | CONSISTENT WITH MINOR NOTES |
| intl-mistral | CONSISTENT WITH MINOR NOTES |
| intl-nvidia | CONSISTENT WITH MINOR NOTES |
| intl-xai | INCONSISTENT |
| cn-kimi | failed (empty output) |

**Majority: CONSISTENT WITH MINOR NOTES.** Four of five answering seats confirmed all 27 round-1
fixes without blocking findings; one seat (xai) accepted most fixes but raised a residual list.

## Adjudication
All xai residual items were independently verified against the source data and the files, and
they were real where verifiable:
1. Temozolomide effect size conflicted between the main text (d=0.58, stale value) and SI-N10
   (d=+0.85 from the NER-1 effect-size table; `results/depmap/ner/ner1_drug_netith_effect.csv`).
2. TF-activity drug association had three unlabelled summaries (-0.098/7 for the primary
   weighted-mean aggregate; -0.11 to -0.19 for estimator variants; -0.238 for the census
   aggregate), and the main text conflated them.
3. Remaining pointer/wording defects: Fig. S8 said "CERES" although DepMap 26Q1 is Chronos;
   Fig. 1B called all 11,069 TCGA samples "tumour and matched-normal"; the Discussion
   immunotherapy sentence contradicted the resistance-consistent OS trend it reports; the
   "all three in SI-N14" null pointer was wrong; the AUC pointer named SI-N14 instead of
   SI-N16; the DrugComb DOI was not where the availability text said; SI-N7 said "four
   irreducibility results" while the main text had become five lines of evidence; SI-D2 cited
   the wrong Table; Table-2 "screening rule" wording had not propagated to the Discussion;
   Fig. S6 and SI-N21 still used "protocol"; the abstract's dR2 phrasing named the wrong
   comparator; the Test-3 screening rule needed its per-cancer exception disclosed; SI-M2 and
   SI-N11 used different edge counts without reconciliation.
All of these were fixed (round-3 context R1-R16). Minor items deliberately not changed:
kimi's absent output, the "Fig. 2C"/"(C)" capitalisation, and the kimi/nvidia observation that
the CL word-count claim cannot be verified without the authors' counting convention (the
cover letter now states 218 words excluding the five structured headings).

## Outcome
After the R1-R16 fixes, the package was sent to a third, final independent confirmation round
(round 3) on the exact final files.
