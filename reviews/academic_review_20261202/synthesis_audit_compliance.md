# Cross-review synthesis + forensic audit + Patterns compliance
Date: 2026-12-02. Package: NetITH → *Patterns* (Cell Press). Branch merge-p01-2026-11.

## A. Reviewer verdicts

| Reviewer | Emphasis | Verdict |
|---|---|---|
| R1 | Technical soundness | Major revision |
| R2 | Originality / importance | Reject (reframe proposal) |
| R3 | Interdisciplinary readability | Major revision |

## B. Findings endorsed by ≥2 reviewers (highest priority)

1. **Superseded cover letter in the package** (R1-M4, R2-m4, R3-M6 — all three).
   Verified: `results/submission/Cover_Letter.pdf` is the CORRECT Patterns/Nov-30
   version; the stale *source* was `results/COVER_LETTER.md` (Nat Comput Sci,
   Aug 1 2026, contradicted claims 8/14 synergy, HR=0.886). **Resolved this
   session**: moved to `docs/archive/COVER_LEtter_SUPERSEDED_NatComputSci_20260801.md`.
2. **Post-selection inference** (R1-M1, R2-M4, R3-M4-adjacent). Non-normalized
   Laplacian chosen after seeing the outcome; all Test-1 p-values conditional.
   Manuscript already discloses; reviewers want a label upgrade ("conditional,
   post-selection" in Table 2) and one selection-adjusted statement.
   *Status: partially addressable by wording; a clean unconditional re-derivation
   on an external set (CTRPv2 as held-out for construction choice) is feasible
   and recommended as a revision.*
3. **Cohort-relative estimand** (R1-M2, R2-m1-adjacent). z-scoring is
   cohort-relative; GDSC/TCGA ~1.9-fold scale gap patched post hoc.
   *Status: disclosed at SI-M4; recommend a reference-subset sensitivity
   (80% subsamples) as the asked-for robustness check.*
4. **NetITH_E naming collision** (R1-m2, R2-m2, R3-M5). The sole positive
   outcome result belongs to a different functional. *Decision needed: rename
   (recommended) vs. keep with stronger flagging.*
5. **Audit-list calibration thin** (R1-M3, R2-M3, R3-S5). 7-member/2-positive
   panel; authors' own binomial bounds 0.16/0.48. *Honest already; no
   short-term fix beyond expanding panel — flagged as "reframe as proposal".*
6. **Proliferation interpretation** (R2-M5). Text says "proliferation does not
   account" while GR_AOC (ρ=0.063) and AUC collapse implicate it.
   **Fixed this session** — sentence now carries the GR_AOC caveat.
7. **CTRPv2 censoring** (R2-m7). 35% right-censoring not stated at first
   mention. **Fixed this session.**
8. **"von Neumann" terminology** (R1 roll-up, R2-m1). Clipped spectrum ≠ strict
   vN entropy (ε up to 18%). *Decision needed: rename vs. retain with explicit
   qualifier — SI-N18 already discloses.*
9. **Null-model scaffold property** (R2-M2 core number, verified below).
   98.3% of degree-preserving nulls ≥281/286 positive — directional
   uniformity is largely a scaffold property. **Fixed this session** — now
   disclosed in main text at Test 1.
10. **Survival spec multiplicity** (R1-m3, R3-M3). Three headline variants
    (0.953/0.83/0.827); Table 1 previously showed the superseded one — already
    fixed in an earlier session (dual-track row). Remaining: figure-legend
    spec labels and 19-vs-20 ≥50-event count — *to verify at formatting pass.*

## C. Forensic consistency audit (main agent, blind to reviewer reports)

Method: systematic checks — every SI-N/M/D/Fig/Table pointer resolves; every
in-text citation has a bibliography entry and vice versa; internal numeric
consistency of headline values; dangling cross-references; declaration
consistency. Result:

- **1 real dangling reference found and fixed**: "(equation 1)" cited twice,
  but no numbered displayed equation exists (formula inline; SI has none).
  Both pointers changed to "(SI-M4)".
- All 27 SI notes / 6 methods / 4 disclosure notes resolve; 15 suppl. figures
  and 31 suppl. tables referenced exist.
- 58 references ↔ in-text citations: full bijection, no orphans.
- Declarations consistent after prior-session fixes (generative-AI parity).
- No arithmetic inconsistencies beyond the previously-disclosed
  dual-estimand pairs (which are documented, not errors).

## D. Patterns (Cell Press) compliance pass

Source: cell.com/patterns authors page + Information for Authors (fetched
2026-12-02).

- Format: Patterns accepts flexible initial submission; STAR Methods not
  required for Patterns (it's a Cell Press data-science journal using the
  standard article format, not Cell Star Methods). Manuscript structure
  (Highlights ≤85 chars, Summary, Bigger picture ~200 words) conforms.
- Generative-AI declaration present and consistent (fixed earlier).
- Resource availability: Lead contact + Materials availability + Data and
  code availability all present; Zenodo DOI and "[dataset]" placeholders
  remain — must be replaced with real values before submission.
- Author list, affiliations, corresponding author present; CRediT
  reformatting optional (narrative accepted).
- No word-limit violations flagged by reviewers for main text; Highlights
  verified ≤85 chars in prior pass.

## E. Post-review changes applied this session (in commit pending)

| # | Location | Change |
|---|---|---|
| 1 | l.55, l.178 | "(equation 1; SI-M4)" → "(SI-M4)" — dangling ref fix |
| 2 | Test 1 paragraph | Disclose null directional-consistency: mean 281/286 (98.3%), 8% reach 286/286 — scaffold property |
| 3 | l.69 CTRPv2 IC50 | Add 35% right-censoring + published-EC50 alternative ρ=0.063 |
| 4 | l.105 proliferation | Add GR_AOC readout caveat (ρ=0.063) to "does not account" claim |
| 5 | l.69 | NER gloss at first use "(network essentiality ranking, NER)" |
| 6 | results/COVER_LETTER.md | Moved → docs/archive/…_SUPERSEDED_… (packaging hygiene) |

## F. Deferred decisions for the author

1. Rename NetITH_E or retain with flag (R1-m2/R2-m2/R3-M5).
2. Rename "von Neumann entropy" → "clipped Laplacian spectral entropy" (R2-m1).
3. Table 2 label: add "conditional, post-selection" tag to Test-1 p-values.
4. Expand audit-panel beyond 7 members (large; may be future work).
5. Zenodo DOI + [dataset] placeholders at formatting stage.
6. Figure-legend spec reconciliation (19 vs 20 types; tertile wording in Fig 2A
   already fixed; pooled-OR caption check pending).
