# Final report (main-agent adjudication) — BioHex final confirmation audit, round 3

- Run: `20261128-215129-independent-Task-Final-round-3-consistency`; mode independent; 5/6 seats
  answered (cn-glm returned an unstructured/empty answer and is recorded absent); cost USD
  0.5906, 435,578 tokens.
- Scope: the exact final MS/SI/CL after the round-1 (D1-D27) and round-2 (R1-R16) fixes.

## Seat verdicts
| Seat | Verdict |
|---|---|
| cn-deepseek | CONSISTENT |
| intl-nvidia | CONSISTENT |
| cn-kimi | CONSISTENT WITH MINOR NOTES |
| intl-mistral | CONSISTENT WITH MINOR NOTES |
| intl-xai | CONSISTENT WITH MINOR NOTES |
| cn-glm | absent (empty/unstructured output) |

**Majority: CONSISTENT (two clear CONSISTENT, three CONSISTENT WITH MINOR NOTES, no INCONSISTENT).**
All seats confirmed all 16 round-2 residuals resolved; the residual notes were traceability
items, not broken results.

## Main-agent adjudication
The residual "minor notes" raised by mistral/xai were verified against source data and fixed
mechanically afterwards (no claim changed):
1. SI-N12 lacked the Moran's I / block-permutation statistics that the main text cites for the
   spatial gradient (source `results/depmap/spatial_autocorrelation.json`: Moran's I=0.975,
   block-permutation empirical p=0.726, nominal radial p=8.6e-19); SI-N12 now distinguishes the
   nominal association from the block-permutation result.
2. Limitations AUC-readout pointer SI-N14 -> SI-N16.
3. Table 2 Test-3 "Pass" row now notes the pooled scope and the per-cancer EL exception.
4. Discussion "see Spatial Transcriptomics above" -> "(SI-N12)".
5. Removed the wrong [18,19] citations from the persister-program null (statistic retained).
Items deliberately not changed: "H.T." initials (correct initials for Ting Hu), Fig. 1D's SD
error bars (explicitly describes SD across the 1,000 rewired nulls), and exact word counts
(counting-convention dependent; the cover letter now states 218 words excluding the five
structured headings).

## Outcome
After these proof-level fixes a short round 4 (three seats) verified R17-R21 on the final
files; its verdict and the resulting submission state are recorded in the round-4 run.
