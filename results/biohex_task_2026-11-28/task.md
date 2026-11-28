# Task: Independent final consistency audit of the NetITH revision package

**Date:** 2026-11-28. **Target journal:** Bioinformatics (Oxford University Press). **Manuscript:** NetITH, a characterized spectral-entropy descriptor of transcription-factor networks, plus a four-test evaluation checklist.

## Background (claimed, to be independently verified - do not trust it)
After a simulated three-reviewer peer review, the submission package was restructured: (i) the main text was compressed from ~8.9k to ~4.9k words of prose by moving full Online Methods to Supplementary Methods SI-M4 and tightening Results/Discussion; (ii) the deliverable claim was demoted from a "reporting standard" to a provisional "four-test evaluation checklist" with an explicit decision-rule table (Table 2); (iii) 20 forensic-consistency defects were fixed; (iv) the cover letter was rewritten for an Original Paper submission. The authors claim that **no numerical result or scientific claim was lost or altered** by the compression and that the package is now **internally consistent**.

## Materials (all supplied as context files)
- `MS_current.md` - current main text (title, abstract, Introduction, Results, Discussion, Online Methods summary, declarations, figure legends, references)
- `MS_pretrim.md` - the pre-restructure main text (previous commit), the reference for claim preservation
- `SI_current.md` - current Supplementary Information (SI-Methods incl. new SI-M4, SI-Notes N1-N21, SI-Discussion D1-D3, figure legends S1-S15, table inventory S1-S27, code map)
- `CL_current.md` - current cover letter and manuscript-information block
- `DEFECT_LIST.md`, `CHANGE_SUMMARY.md`, `VERIFICATION.md` - claimed fixes and machine checks

## Required checks (address each explicitly, with short quotes and section pointers)

1. **Number/claim preservation.** Systematically compare `MS_pretrim.md` and `MS_current.md` Results/Discussion. Enumerate every numeric value, effect size, confidence interval, p-value, count or percentage in the pretrim Results/Discussion that is **missing or altered** in the current version. A number may have moved to the SI (Methods or SI notes) only if it is still present in `SI_current.md` or is clearly redundant wording rather than a claim; flag any scientific claim that was dropped (not just adjectives). Produce a table of flagged items: `pretrim value/claim | current location | status (PRESENT/MOVED/ALTERED/MISSING)`.
2. **Defect verification.** For each defect A1-A21 in `DEFECT_LIST.md`, mark FIXED / NOT FIXED / REGRESSED, with the current quote and location supporting the verdict.
3. **New inconsistencies.** Check numbers against each other across MS/SI/CL (abstract vs Results vs SI; ORs/HRs/CIs; sample and gene counts; percentages). Check table numbering (Table 1, Table 2, Supplementary Tables S1-S27), figure citation coverage (Fig. 1a-d, 2a-d, 3a-h, 4a-d, S1-S15), resolution of SI-M4/SI-N references, the "equation 1" label, the abstract word count (claimed 210), display-item counts (4 main figures, 2 main tables, 15 SI figures, 27 SI tables) and the claimed main-text word count. Report every mismatch as a numbered finding with severity (blocking / major / minor).
4. **Positioning consistency.** Does any part of MS/SI/CL still claim a validated "reporting standard" or otherwise overstate the checklist? Does the abstract/title/cover letter match the provisional-checklist positioning and the bounded results?
5. **Residual scientific risk.** Identify scientific caveats or qualifiers that the compression weakened even if no hard inconsistency results (e.g., a caveat sentence reduced to a clause). Rate each as major/minor.

## Output contract
Each seat must return, in English and no more than 1,400 words:
1. **VERDICT**: one of `CONSISTENT`, `CONSISTENT WITH MINOR NOTES`, `INCONSISTENT`.
2. Number/claim preservation: table of flagged items only (write "No missing or altered numbers/claims identified" if none).
3. Defect verification: compact list A1-A21 with status (FIXED/NOT FIXED/REGRESSED).
4. New inconsistencies: numbered findings with severity and evidence quotes.
5. Positioning: one paragraph with any residual overclaim quote(s).
6. Residual scientific risks: bullet list.

Rules: work only from the supplied files (do not browse the web; no external literature); do not invent locations; if something cannot be verified from the supplied files, write "not verifiable from supplied files"; quote exact text when reporting an issue; do not treat the change summary or verification report as evidence.
