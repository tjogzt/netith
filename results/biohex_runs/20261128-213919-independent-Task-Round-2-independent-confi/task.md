# Task: Round-2 independent confirmation audit of the NetITH revision package

**Date:** 2026-11-28. **Context:** A previous six-model independent audit (round 1) judged the NetITH revision package "INCONSISTENT" (4 of 5 answering seats) because of several confirmed defects. The authors have now fixed those defects and request an independent confirmation that the package is consistent before submission (target: Bioinformatics, OUP, Original Paper).

## Materials (context files)
- `MS_fixed.md` - current main text (title, abstract, Introduction, Results, Discussion, Online Methods summary, declarations, figure legends, references)
- `MS_pretrim.md` - the pre-restructure main text (reference for claim preservation)
- `SI_fixed.md` - current Supplementary Information (SI-Methods incl. SI-M4, SI-Notes N1-N21, SI-Discussion, figure legends S1-S15, table inventory S1-S27, code map)
- `CL_fixed.md` - current cover letter and manuscript-information block
- `ROUND1_FINDINGS.md` - the round-1 findings and the fixes claimed by the authors
- `VERIFICATION2.md` - authors' machine checks (do not treat as evidence; verify independently)

## Required checks
1. **Fix verification.** For every D1-D27 item in `ROUND1_FINDINGS.md`, mark RESOLVED / NOT RESOLVED / PARTIALLY RESOLVED, quoting the current text that supports the verdict. Also confirm that no fix reintroduced an earlier problem (e.g., the two restored Results bullets must not duplicate numbers or contradict the surrounding text).
2. **Remaining/inconsistent items.** Re-check the same consistency dimensions that round 1 used: numbers across MS/SI/CL (effect sizes, CIs, p-values, counts, percentages), table numbering (Table 1/2, S1-S27), figure citations (Fig. 1a-d, 2a-d, 3a-h, 4a-d, S1-S15), SI-M4/SI-N references, equation numbering, display-item counts, claimed abstract and main-text word counts, and the abstract-vs-Discussion verdicts for Tests 2 and 4. Report only mismatches you can quote from the supplied files, with severity (blocking / major / minor).
3. **Scientific-claim preservation.** Compare `MS_pretrim.md` and `MS_fixed.md` Results/Discussion once more: any numeric value or scientific claim that is still missing or altered? (The methods detail was deliberately moved to SI-M4; a number counts as preserved if it is in the SI.)
4. **Positioning.** Confirm that no part of MS/SI/CL still claims a validated "reporting standard" or otherwise overstates the provisional four-test checklist.
5. **Residual risks.** Note any remaining caveat-weakening or reviewer-facing risk.

## Output contract (each seat, English, max 1,200 words)
1. **VERDICT**: `CONSISTENT`, `CONSISTENT WITH MINOR NOTES`, or `INCONSISTENT`.
2. Fix verification: compact table D1-D27 with RESOLVED / NOT RESOLVED / PARTIALLY RESOLVED (one line each; cite the current text for partial/not-resolved).
3. Remaining inconsistencies: numbered findings with severity and quotes; write "No remaining inconsistencies identified" if none.
4. Claim preservation: only still-missing/altered items (write "None identified" if none).
5. Positioning: one paragraph, quoting any residual overclaim.
6. Residual risks: bullets.

Rules: work only from the supplied files; no web browsing; do not invent locations; quote exact text; if something cannot be verified from the supplied files, say "not verifiable from supplied files". Do not trust ROUND1_FINDINGS or VERIFICATION2 as evidence - check the current files.
