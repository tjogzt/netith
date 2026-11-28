# Round-2 residuals and the fixes now claimed

Round 2 (independent confirmation audit, 2026-11-28) returned four CONSISTENT WITH MINOR NOTES
and one INCONSISTENT (kimi failed to return text; nemotron answered this time). The main agent
verified the residual items against the files and fixed them as follows. Verify each against
the supplied final files; then give a final consistency verdict.

| ID | Round-2 residual finding | Claimed fix now in package |
|---|---|---|
| R1 | Temozolomide effect size conflicted: main text d=0.58 vs SI-N10 d=+0.85 (and stale values for oxaliplatin/BI-2536/CPI-637) | main-text sentence rewritten to "the largest single-drug effect sizes being for DNA-replication (temozolomide, d=0.85 under the NER-1 effect-size definition; SI-N10), mitotic and chromatin-modifying agents"; the stale 0.58/0.63/0.55/0.54 values are gone |
| R2 | TF-activity drug association had three incompatible summaries: main text -0.098/7; SI-N16 -0.11 to -0.19 (9-11); SI-N20 census -0.238 | main text now states -0.098 for the primary weighted-mean variance aggregate (7/286 positive) and -0.11 to -0.238 across estimator definitions (SI-N16/SI-N20); SI-N16 now names the primary weighted-mean aggregate explicitly |
| R3 | Fig. S8 legend said CRISPR gene effect "(CERES)" while the data are DepMap 26Q1 Chronos | now "(Chronos)" |
| R4 | Fig. 1B legend said "TCGA (n=11,069 tumour and matched-normal samples)" | now "TCGA (n=11,069 samples: primary tumours, matched normals and other)" |
| R5 | Discussion opening said "neutral in the neoadjuvant and immunotherapy contexts" against a resistance-consistent immunotherapy OS trend | now "neutral in the neoadjuvant context and neutral-to-resistance-consistent in immunotherapy" |
| R6 | Main text said the three null designs were "all three in SI-N14", but SI-N14 holds only the directed configuration-model null (0.127) while the 0.140 census null is in SI-N20 and z=3.45 is not in the SI | now cites the directed configuration-model design (SI-N14) and the canonical census design (mean 0.140; SI-N20) separately; no z=3.45 claim |
| R7 | AUC median rho cited to SI-N14 while the value (0.022) is in SI-N16 | pointer changed to SI-N16 and value written as 0.022 |
| R8 | Data Availability said the DrugComb DOI is in SI-M4 Data Provenance, which does not contain it | now gives the DOI inline: Zenodo 10.5281/zenodo.11102665 |
| R9 | SI-N7 said "The four irreducibility results" while the main text now has five lines of evidence | SI-N7 now says "five lines of evidence" and lists all five (including cell-line drivers) |
| R10 | SI-D2 cited Supplementary Table 11 for the expression-MAD directional consistency, but Table 11 is the expression-stratification landscape; Table 13 is the ITH benchmark | citation changed to Supplementary Table 13 |
| R11 | Discussion still used "Gate:" for Tests 1 and 3 while Table 2 uses provisional screening rules | now "Screening rule (provisional):" in both places |
| R12 | Fig. S6 legend title still said "(protocol calibration)" | now "(checklist calibration)" |
| R13 | SI-N21 still said "the protocol's acceptance-direction calibration", "component of the protocol", "the protocol's in-system requirements" | all changed to "checklist" |
| R14 | Abstract said the incremental R2 (0.0019) was "over a dispersion baseline", whereas SI-N3 defines it as incremental prediction beyond lineage and expression features | now "adds little incremental prediction beyond lineage and expression features (dR2=0.0019)" |
| R15 | Test 3 screening rule could be attacked because per-cancer depth rho=-0.422 (EL) exceeds the |rho|>0.3 rule although the pooled rho is -0.114 | Test 3 sentence now notes the per-cancer EL value and points to SI-N14 |
| R16 | SI-M2 used 695 CollecTRI edges while SI-N11 used 511 edges without reconciliation | SI-M2 now states 695 edges within the 266-gene set and that the primary per-patient pipeline retained 511 edges after expression-coverage filtering (SI-N11) |

Round-2 also confirmed that all D1-D27 fixes from round 1 are present. Kimi failed in round 2 (empty output, recorded as absent). The abstract is now 218 words excluding the five structured headings; the cover letter states that count.
