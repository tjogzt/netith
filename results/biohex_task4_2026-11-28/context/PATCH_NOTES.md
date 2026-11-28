# Round-3 residual notes and the mechanical fixes applied afterwards

Round 3 returned 2 x CONSISTENT and 3 x CONSISTENT WITH MINOR NOTES (one seat returned an
unstructured/empty answer and is recorded absent). No seat returned INCONSISTENT. The remaining
"minor notes" were verified against source data and fixed mechanically; no claim, number or
scientific statement was changed by these edits.

| ID | Round-3 note | Fix applied |
|---|---|---|
| R17 | Spatial caveat mismatch: the main text cites Moran's I ~0.98 and block-permutation p=0.73 to SI-N12, but SI-N12 lacked both and still called the radial gradient "statistically significant" (p=8.61e-19) | SI-N12 now says the radial association was "nominally significant" and adds "NetITH is strongly spatially autocorrelated (Moran's I=0.975) and the association does not survive a spatial block-permutation correction over 100 blocks (empirical p=0.726; results/depmap/spatial_autocorrelation.json)" |
| R18 | Limitations still pointed the AUC readout result to SI-N14 | pointer changed to SI-N16 |
| R19 | Table 2 Test 3 "Pass" row did not mention the per-cancer EL depth exception described in the prose | cell now reads "Pass: max abs(rho)=0.093; depth rho=-0.114 (pooled; per-cancer EL exception, SI-N14)" |
| R20 | Discussion said "see Spatial Transcriptomics above", but no such heading exists | replaced by "(SI-N12)" |
| R21 | "persister programs [18,19]" cited refs 18/19 that are not persister-program sources | citation removed; the claim remains with its statistic (Fisher p=0.96; Supplementary Fig. 13) |

Items deliberately not changed: author contributions use initials "H.T." for Ting Hu (standard
initials for surname Hu); Fig. 1D's explicitly labelled SD error bars describe SD across the
1,000 rewired nulls and are consistent with the SI convention; exact word counts depend on the
authors' counting convention.
