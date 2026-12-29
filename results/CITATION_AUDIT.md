# Citation Audit Report

**Date:** 2026-12-29  
**Manuscript:** `results/MANUSCRIPT_DRAFT.md`  
**Total entries:** 57 (40 literature references + 17 `[dataset]` entries)  
**Overall verdict:** **WARN** — all entries exist and are cited; all 40 literature DOIs match Crossref; two dataset landing URLs returned HTTP 410/503; no wrong-context citations found.

## Summary

| Verdict | Count |
|---|---:|
| KEEP | 55 |
| FIX | 2 |
| REPLACE | 0 |
| REMOVE | 0 |

## Layer 1–2: Existence and metadata

- **Literature (refs. 1–30 and 48–57):** all 40 DOIs resolve through Crossref; titles, author strings, journals, volumes and pages match canonical records. Refs. 48–57 were added in revision to cover prior network-entropy/tumour-heterogeneity/drug-response work, reporting frameworks (TRIPOD, REMARK, PROBAST), and TF-activity resources (SCENIC, DoRothEA).
- **Dataset entries (refs. 31–47):** GEO, NCT02108652, DrugComb v1.4, CELLxGENE and CollecTRI identifiers verified; ref. 43 now carries the full dataset UUID.

## Layer 3: Context

- All 57 entries are cited in the main text; refs. 15 (Sobel) and 27 (DrugComb) were added at the mediation-methods and DrugComb-concordance sentences; the newly added refs. 48–57 are cited in the Introduction and Discussion positioning.
- Refs. 1 and 26 were normalized to the published US title spellings.

## Findings requiring attention

### FIX: ref. 31 — GDSC landing URL
Automated check returned HTTP 410. Replace with a stable dataset URL or current CancerRxGene portal URL and recheck before submission.

### FIX: ref. 45 — PharmacoDB landing URL
Automated check returned HTTP 503. Verify the live portal and replace with a stable dataset URL if the outage persists.

### Note: ref. 47 — 10x spatial datasets
Landing page only; specific 10x dataset identifiers are not itemized.

## Verification sources
Crossref REST API; NCBI E-utilities GEO; ClinicalTrials.gov; Zenodo API; CELLxGENE/10x/PharmacoDB landing checks. No separate external LLM reviewer was used.
