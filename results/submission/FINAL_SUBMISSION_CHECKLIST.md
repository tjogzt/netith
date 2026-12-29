# Final submission checklist (Patterns, Cell Press)

**Prepared**: 2026-12-29
**Manuscript**: NetITH, a transcription-factor network entropy score, shows lineage- and readout-dependent drug associations: a boundary characterization and provisional audit checklist
**Target**: *Patterns* (Cell Press), research article, format-free initial submission
**Corresponding author**: Tao Zhu (zhutao@tjh.tjmu.edu.cn; ORCID 0009-0001-0779-2245)
**First author**: Qingqing Mo (ORCID 0009-0000-2946-2362)

## Canonical deliverables

**Single source of truth.** `results/MANUSCRIPT_DRAFT.md` (main text) and `results/submission/Supplementary_Information.md` (SI) are the editable sources; `.tex`, `.pdf` and `.docx` in this directory are generated from them (`scripts/08_tests/build_submission_pdfs.py` for tex/pdf; pandoc for docx). Edit the markdown, then regenerate; do not edit the tex/docx by hand.

| File | Format | Pages / size | Notes |
|---|---|---|---|
| `MANUSCRIPT_DRAFT.pdf` | PDF | 25 pages | Canonical built PDF, justified, 0 missing glyphs |
| `MANUSCRIPT_DRAFT.tex` | LaTeX source | — | Pandoc + xelatex pipeline |
| `MANUSCRIPT_DRAFT.docx` | Word | 44 KB | Regenerated 2026-12-23 from the current markdown |
| `Supplementary_Information.pdf` | PDF | 63 pages | 0 missing glyphs |
| `Supplementary_Information.tex` | LaTeX source | — | Same pipeline |
| `Supplementary_Information.docx` | Word | 2.9 MB | Regenerated 2026-12-23 with embedded figures |
| `Cover_Letter.pdf` | PDF | 3 pages | Dated 2026-12-28 |
| `Cover_Letter.docx` | Word | Current | Regenerated 2026-12-23 |
| `Author_Biosketches.docx` | Word | Current | Regenerated 2026-12-06 |
| `graphical_abstract.png` / `.pdf` | Image | 4800 x 2700 px | Regenerated with current PRISM numbers |
| `figures/` | Images | 300 dpi | 3 main figures + 18 supplementary figures + panel files |
| `tables/`, `source_data/` | CSV | — | Rendered tables and per-panel source data |
| `SHA256_MANIFEST.txt` | Text | 175 entries | Checksums for the submission files |
| `REPORTING_SUMMARY.md` | Markdown | — | Updated author order, funding, survival and replication numbers |
| `eTOC_blurb.md` | Markdown | 73 words | eTOC blurb (≤80 words) |
| `INVENTORY_OF_SUPPORTING_INFORMATION.md` | Markdown | — | Current inventory: 3 main figures, 2 main tables, 18 SI figures, 32 numbered SI tables, 29 notes |
| `SI_MAPPING_TABLE.md` | Markdown | — | Regenerated: all 36 SI items map to a main-text token |
| `DATA_PACKAGE_MANIFEST.md` | Markdown | — | Includes addendum for the review-response analyses |

## Compliance and verification

- Title: **169 characters including spaces** (above the 145-character limit previously recorded; verify the current *Patterns* title limit before submission).
- Summary: **150 words** (limit 150).
- Highlights: 4 bullets of 56 / 44 / 83 / 65 characters (limit 85 each).
- Bigger picture: 179 words (limit 300).
- eTOC blurb: 73 words (limit 80; `eTOC_blurb.md`).
- Narrative main text (Introduction, Results, Discussion): **6,722 words** excluding Table 1–2; Patterns describes research articles as typically ~5,000–7,000 words
  with no strict limit. With Experimental procedures: ~8,100 words.
- Display items: 3 main figures and 2 main tables (Patterns sets no strict limit).
- References: 57/57 cited (40 literature references + 17 dataset entries, numbered by first citation, superscript in text;
  41 supplemental references numbered [S1]–[S41] in the SI).
- SI items: 29 notes (SI-N0 is a navigation note), 32 numbered tables (S1–S32), 18 supplementary figures.
- Author metadata: 7 authors, 7 ORCIDs, funding grants 82403759/82403616/82403469 and both
  affiliations consistent across manuscript, SI, cover letter and biosketches.
- Machine checks: `verify_consistency.py` **32/32**; `verify_r_figures.py` **19/19 composite
  figures, 73 panel files**; canonical PDFs contain **0 missing glyphs**; SHA-256 manifest has
  **175 entries** and matches the current files.
- Data and code availability: all primary data public and listed with accessions; analysis code at
  https://github.com/tjogzt/netith; archived at Zenodo, DOI 10.5281/zenodo.25721367; processed matrices and rendered tables in the submission
  package; large matrices and checksums described in `DATA_PACKAGE_MANIFEST.md`.

## Build environment

- `xelatex` is on the default PATH (`/usr/local/bin/xelatex` wrapper to TeX Live 2025).
- `newunicodechar.sty` is vendored in `scripts/08_tests/tex/` and added to `TEXINPUTS` by
  `scripts/08_tests/build_submission_pdfs.py`.
- Canonical build: `/opt/anaconda3/bin/python scripts/08_tests/build_submission_pdfs.py`
  (followed by two xelatex passes; see `ENVIRONMENT.txt`).
- DOCX files: `pandoc <source>.md -o <output>.docx` from the appropriate directory
  (`results/submission/` for the SI so embedded figure paths resolve).

## Pre-submission actions still owned by the authors

1. Zenodo v5.9 **published** (DOI 10.5281/zenodo.25721367); GitHub tag **v5.9** pushed at `8ada938`. Current text revision is committed but **not tagged**; decide whether to fold into v5.9 (would require moving a published tag) or issue a new v5.9.1 release.
2. Optional: check journal reference style at revision (initial submission is format-free).
3. Confirm author order, corresponding author and funding text one last time in the submission
   system.

## Review-response analyses included in the current package

- Laplacian-normalization recomputation and six-candidate construction-selection analysis.
- Independent PRISM 19Q4 frozen-construction re-estimation from CCLE expression (median
  rho=0.007; 2/1,448 compounds at FDR<0.05) and carried-over comparison (median rho=-0.017).
- Independent CCLE NP24 expression/response panel (median rho=0.065 log10(IC50); 0.007 for PRISM).
- Matched-graph and matched node/edge signaling-entropy comparators.
- Published SCENT v1.2 external signaling-entropy pipeline run on the GDSC panel (HPRD PPI;
  median drug rho=-0.263, 13/286 positive; SR vs NetITH Spearman -0.19) with scripts and outputs
  under `scripts/02_controls/scent_external/` and `results/control/scent_*`; the opposite-sign
  result on the external scaffold is reported in Results and SI-N20H.
- Reconstructability under a common five-fold CV; NER coefficient provenance; expanded
  eleven-member acceptance-direction calibration panel (sensitivity 0.5, specificity 1.0 with the
  added positives failing to transfer).
- Common-glossary and figure-legend accessibility pass; focused-set node/edge accounting table.
