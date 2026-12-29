# Figure 1A — cns-figure-skill review (2026-12-29)

**Verdict: PASS after restyle** (structure unchanged; style corrected).

## Changes made
- Math labels now use italic variables and true super/subscripts via `ggtext`/HTML: `A^T`, `λ_1 … λ_n`, `ρ_i`, `λ_i`, `log_2`, `H`.
- `Eigendecomp.` expanded to `Eigendecomposition`; `vN entropy` expanded to `von Neumann entropy`.
- Header/formula hierarchy: 8.5 pt bold headers, 8.0 pt regular formulas; Arial maintained.
- Box borders reduced to 0.65 pt (final box 0.7 pt); fill alpha reduced to 0.07/0.08; bottom-row padding adjusted.
- Connectors darkened to #5F6F66, 0.65 pt, rounded joins; arrowheads reduced to 1.0 mm; wrap paths routed as single rounded paths.
- Color semantics: green for graph-construction/entropy steps (first five boxes), ochre reserved for the final NetITH scalar output; NetITH box adds "scalar output" to balance the row.

## QA
- Source: `code/R/figures/fig01_definition.R`; regenerated `Fig1_netith_definition_distribution.pdf/png` (174 × 132 mm).
- `verify_consistency.py`: 32/32 PASS.
- No caption overflow, no main-text overflow; Atlas 21 figures/manifest hashes match.
- Only spans below 8 pt are deliberate 6.4 pt math superscripts/subscripts in Panel A; body text remains 8.0–8.5 pt.
