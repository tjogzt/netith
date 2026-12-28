# Citation Audit Report

**Date:** 2026-12-29  
**Manuscript:** `results/MANUSCRIPT_DRAFT.md`  
**Total entries:** 47 (30 literature references + 17 `[dataset]` entries)  
**Overall verdict:** **WARN** — all entries exist and are cited; all 30 literature DOIs match Crossref; two dataset landing URLs returned HTTP 410/503; no wrong-context citations found.

## Summary

| Verdict | Count |
|---|---:|
| KEEP | 45 |
| FIX | 2 |
| REPLACE | 0 |
| REMOVE | 0 |

## Layer 1–2: Existence and metadata

- **Literature (refs. 1–30):** all 30 DOIs resolve through Crossref; titles, author strings, journals, volumes and pages match canonical records. Refs. 12 and 23 retain their print years (2019 and 2016); Crossref displays the earlier online dates.
- **Dataset entries (refs. 31–47):**
  - GEO accessions **GSE25066, GSE20194, GSE131907, GSE120575, GSE72056, GSE123139, GSE115978** all verified through NCBI E-utilities (GEO DataSets).
  - **NCT02108652** (IMvigor210) resolves through ClinicalTrials.gov.
  - **DrugComb v1.4** Zenodo record `11102665` verified through the Zenodo API; the reference already notes the local-copy absence and on-demand acquisition.
  - **CELLxGENE** entry now carries the full dataset UUID `134d34af-cbcd-4837-9310-3d1f83ec6f18`.
  - **CollecTRI** ref. 44 is explicitly an archived dataset snapshot and cross-references the published resource in ref. 11; it is not a duplicate literature citation.

## Layer 3: Context

- All 30 literature citations are used in a context supported by the cited work (network entropy, spectral graph entropy, TCGA/clinical data, meta-analysis, growth-rate metrics, multiple-testing correction, pharmacogenomic panels, AP-1 biology, stemness, and single-cell potency).
- Refs. **15 (Sobel)** and **27 (DrugComb)** were not cited in the main text before this audit; superscript citations were added at the mediation-methods sentence and the DrugComb concordance sentence respectively. All **47/47** entries are now cited.
- Refs. 1 and 26 were normalized to the published US title spellings (`tumor`, `tumorigenesis`).

## Findings requiring attention

### FIX: ref. 31 — GDSC landing URL
- Entry: `https://www.cancerrxgene.org/`
- Automated check returned **HTTP 410**. The resource is real and widely used, but this landing URL is not currently retrievable; replace with a stable dataset URL or the current CancerRxGene portal URL and recheck before submission.

### FIX: ref. 45 — PharmacoDB landing URL
- Entry: `https://pharmacodb.ca/`
- Automated check returned **HTTP 503** (temporary/unavailable). Verify the live portal and replace with a stable dataset URL if the outage persists.

### Note: ref. 47 — 10x spatial datasets
- Entry points to the 10x datasets landing page, not individual dataset identifiers. Consider adding the exact Visium/Xenium dataset IDs if the portal provides persistent identifiers.

## All-clean entries

Refs. 1–30 and 32–44, 46–47 are KEEP. Machine-readable ledger: `results/CITATION_AUDIT.json`.

## Verification sources
- Crossref REST API (`api.crossref.org/works/<DOI>`)
- NCBI E-utilities GEO (`eutils.ncbi.nlm.nih.gov`)
- ClinicalTrials.gov, Zenodo API, CELLxGENE/10x/PharmacoDB landing checks
- No separate external LLM reviewer was used; this audit used direct metadata and accession lookups.
