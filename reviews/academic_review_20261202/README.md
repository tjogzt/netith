# Academic peer-review package — NetITH → Patterns (2026-12-02)

Simulated review per the `academic-paper-reviewer` skill: three mutually blind
reviewer reports (independent subagent contexts), a forensic consistency audit
by the main agent (not fed back to reviewers), a cross-review synthesis, and a
Patterns compliance pass.

## Contents
- `reviewer1_technical.md` — emphasis: technical soundness → **Major revision**
- `reviewer2_originality.md` — emphasis: originality/importance → **Reject** (reframe proposal)
- `reviewer3_readability.md` — emphasis: interdisciplinary readability → **Major revision**
- `synthesis_audit_compliance.md` — cross-review synthesis + forensic audit + Patterns compliance

## Post-review fixes already applied (commit this session)
1. Dangling "(equation 1)" cross-references removed (×2; no displayed equation exists).
2. Main text now discloses that degree-preserving nulls average 281/286 (98.3%)
   directionally positive (8% reach 286/286) — scaffold property of directional consistency.
3. CTRPv2 IC50 35% right-censoring + published-EC50 alternative (ρ=0.063) disclosed at first mention.
4. Proliferation sentence qualified with the GR_AOC readout-level caveat (SI-N19/N25).
5. NER-1 forward-reference glossed.
6. Superseded Nature-Computational-Science cover letter moved out of the
   submission tree → `docs/archive/COVER_Letter_SUPERSEDED_NatComputSci_20260801.md`.
   (The submitted `results/submission/Cover_Letter.pdf` was verified to be the
   correct Patterns version — the concern was packaging hygiene, not content.)
