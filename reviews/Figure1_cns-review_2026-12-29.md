# Figure 1 — cns-figure-skill review (2026-12-29, final)

**Verdict: PASS.** Figure 1 is publication-ready after the two minor consistency edits requested in the prior review.

## Final edits
- Panel D `CollecTRI network` bar changed from ochre (`COL_NER`) to deep green (`COL_NETITH`), so ochre is reserved for the final NetITH output in Panel A; the null bar remains light grey-green.
- Figure 1 caption formula notation aligned with Panel A: `A + Aᵀ`, `ρᵢ = λᵢ/Tr(L)`, `H = −Σ ρᵢ·log₂ ρᵢ`.
- Panel A retains the 2026-12-29 restyle: italic variables, true super/subscripts, 8.5 pt bold headers / 8.0 pt formulas, 0.65 pt borders, lighter fills, rounded connectors, gold final box.

## QA
- `verify_consistency.py`: 32/32 PASS.
- `check_cover_consistency.py`: mismatches `[]`.
- `check_main_text_bounds.py`: no text overflow.
- Atlas page 2 (`cns_fig1_kit.audit_pdf_print`): Type 3 = 0; text collisions = 0; line-through-text = 0; warnings/errors = none.
- Figure 1 source: 174 × 132 mm; Atlas page 2 is unchanged in layout and still 17.4 × 13.2 cm.
- Only spans below 8 pt are deliberate 6.4 pt math super/subscripts in Panel A; body labels are 8.0–8.5 pt.
- Manifest: 21 figures, all source hashes match.
