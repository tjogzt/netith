# Patterns reformat spec (lead-authored, 2026-11-30)

Reformat `results/MANUSCRIPT_DRAFT.md` for Cell Press **Patterns** (research article). The new front-matter text below is final wording — insert verbatim, do not rewrite. Everything else is mechanical restructuring of the existing text. No new analyses, no number changes.

## 1. Front matter (replace the whole `## ABSTRACT` block, from "## ABSTRACT" through the "**Supplementary information:**" line)

Section order after the author/affiliation block must be:

```
## The bigger picture
## Highlights
## Summary
## Data science maturity
## Introduction
```

- **The bigger picture** (one section, ~200 words, verbatim):

"Computational biology is full of scores that promise to summarize the state of a cell's regulatory wiring in a single number, and such scores are often adopted as biomarkers before anyone has checked what they actually measure. This study takes one such score — the entropy of a transcription-factor network — and puts it through a systematic audit across drug-response screens, tumour cohorts, single-cell and spatial data.

The results are a cautionary tale. The score looks impressive at first, correlating with drug resistance for every drug in one screening panel. But the correlation largely comes from which tissue a cell line happens to be from, disappears when the response is read differently, transfers inconsistently to other panels, and does not beat a much simpler baseline. Its clinical associations are similarly weak. The useful product of the study is the audit itself: a four-test checklist (network-null model, scalar baseline, confounding control, and external-system transfer) that can be run on any proposed network-state score. The broader message for data-heavy biology is that a well-documented negative result — knowing exactly where a score works and where it fails — is as valuable as a positive one."

- **Highlights** (4 bullets, ≤85 characters each, verbatim):
  - A transcription-factor network entropy associates with drug response in two panels
  - The association is largely between lineages and absent on other readouts
  - Neither proliferation rate nor expression dispersion explains the score
  - A provisional four-test audit list is proposed for network-state scores

- **Summary** (single paragraph ≤150 words, verbatim):

"Network-state scores summarize how transcription factors are wired to their targets, but most are proposed as biomarkers before their behaviour is characterized. NetITH is a spectral entropy of a curated transcription-factor network, computed for each sample. Across pharmacogenomic panels its drug-response association recurs (median Spearman rho=0.23 in GDSC; 0.19 in CTRPv2) yet lies largely between cell lineages, is absent for GDSC AUC and PRISM readouts, does not exceed same-gene expression dispersion, and is unchanged by doubling-time adjustment. Its TCGA survival, neoadjuvant and single-cell associations are weak and construction-dependent. The transferable contribution of this study is a provisional four-test audit list — topology+sign null, scalar baseline, confounding control, external-system transfer — for evaluating any network-state descriptor before cross-system use."

- **Data science maturity** (verbatim):
"DSML 3 — Development/pre-production: the descriptor and the audit list have been evaluated across multiple datasets and problem domains (pharmacogenomic panels, pan-cancer survival, neoadjuvant and immunotherapy cohorts, single-cell and spatial data), with open code and archived inputs."

## 2. Structural conversions (mechanical)

- `## INTRODUCTION` → `## Introduction`; `## RESULTS` → `## Results`; `## DISCUSSION` → `## Discussion`.
- `## Online Methods` → `## Experimental procedures`. Inside it, insert at the top:
  ```
  **Resource availability.**
  - **Lead contact.** Requests for further information should be directed to and will be fulfilled by the lead contact, Tao Zhu (zhutao@tjh.tjmu.edu.cn).
  - **Materials availability.** This study did not generate new unique reagents or datasets beyond the processed matrices released publicly.
  - **Data and code availability.** [then fold in the existing `### Data Availability` and `### Code Availability` contents under this bullet/paragraph]
  ```
  Delete the standalone `### Data Availability` and `### Code Availability` sections after folding (keep their text inside the Data and code availability paragraph).
- `### Competing Interests` → `### Declaration of interests` (same content).
- After Declaration of interests add `### Declaration of generative AI`: "During the preparation of this work, the authors used large-language-model-based tools for internal consistency checking and language review. The authors reviewed and edited all content and take full responsibility for the content of the publication."
- `## SUPPLEMENTARY INFORMATION` → `## Supplemental information`, body text → "Supplemental information (27 notes, 31 tables, 15 figures) can be found online alongside this article."
- `## FIGURE LEGENDS` → `## Figure legends` (content unchanged).
- Keep `## REFERENCES` (numbered style already matches Cell Press).
- Author block: keep as is (names/affiliations/corresponding already present).

## 3. Retarget the submission documents from Briefings in Bioinformatics to Patterns

- `docs/COVER_LETTER.md` and `results/submission/Cover_Letter.tex` (and any cover-letter source): retarget to **Patterns** (Cell Press). Sell points to keep: (i) the four-test audit list as the transferable methodological contribution; (ii) the honest negative/limited results as a deliberately documented case study; (iii) fit with Patterns' data-science-and-reproducibility audience; (iv) bigger-picture and DSML-3 framing. Remove BiB-specific lines (journal name, scope references, "Original Paper" article type if stated). Keep it one page.
- `docs/PRESUBMISSION_ENQUIRY.md` and `docs/PRESUBMISSION_ENQUIRY_EMAIL.md`: retarget the addressee and journal name to Patterns; update article-type wording to a Patterns research article; keep the summary of findings consistent with current numbers (CTRPv2 0.194/0.133, GDSC AUC 0.019, PRISM 0.002, lineage-adjusted ≤0.061, per-SD meta HR 0.953). Fix the stale "context-dependent" clause in the cover letter (sentence "Clinical associations are context-dependent and inconclusive" → "Clinical associations are lineage-, readout- and construction-dependent and inconclusive").
- `results/submission/GITHUB_README.md`, `REPORTING_SUMMARY.md`, `DATA_PACKAGE_MANIFEST.md`: replace any "Briefings in Bioinformatics"/"Bioinformatics online" mentions with Patterns-appropriate wording.
- `README.md`: update the "Manuscript"/target-journal line if it names a journal.

## 4. Cleanup flags (only these)

- `results/submission/AI_use_disclosure.md` exists already — leave it; the new Declaration of generative AI covers the manuscript.
- In `docs/` or root: if any file still says the target is Briefings in Bioinformatics or references OUP-style abstract format, fix it and list it in the report.

## 5. Build, verify, commit

- Rebuild manuscript/SI/cover-letter tex/pdf/docx per `results/submission/conversion_record.md` (most recent commands), regenerate SHA256_MANIFEST.txt, append a dated conversion_record entry.
- Run `/opt/anaconda3/bin/python scripts/08_tests/verify_consistency.py` and `/opt/anaconda3/bin/python -m pytest tests/ -q` → `/tmp/merge_verify5.txt`. SI-pointer self-check again.
- Grep the manuscript for: `ABSTRACT`, `Motivation:`, `Availability and implementation`, `Contact:`, `Bioinformatics online`, `Online Methods`, `Competing Interests` — report remaining hits.
- Commit on `merge-p01-2026-11` (no push): `Reformat the manuscript package for Patterns (Cell Press)`, one-line body, Devin trailer lines as before. Add only touched paths.

## Return
- Commit hash; whether all §1 wording landed verbatim (list each of the five front-matter pieces with its placement line number); sections folded; docs retargeted (per file, one line); build pages; verify counts; grep hits; anything left (esp. graphical abstract, which is NOT to be produced this round — just flag it as outstanding for submission).
