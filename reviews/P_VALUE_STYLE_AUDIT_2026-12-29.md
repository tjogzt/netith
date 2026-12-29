# p-value notation audit — Patterns submission (2026-12-29)

## Journal convention
- Patterns' *Final File Requirements* do not prescribe a separate p-value notation.
- Published Patterns research articles use lowercase `p`, spaces around the operator, and a multiplication-sign/superscript format for very small values, e.g. `p = 0.008`, `p < 0.001`, `p = 8.2 × 10⁻³`, and `p = 7.04 × 10⁻⁴` (e.g. Patterns article S2666-3899(25)00323-X; S2666-3899(20)30258-0).
- Accordingly, the submission now uses **`p = 1.5 × 10⁻¹³`**, not `p=1.5e-13`.

## Changes
- `results/MANUSCRIPT_DRAFT.md`: 93 p-value expressions standardized to `p = ...`, `p < ...`, `p ≥ ...`; scientific notation converted to `× 10` with Unicode superscripts.
- `results/submission/Supplementary_Information.md`: 170 p-value expressions standardized; all `e`-notation p values converted.
- `results/submission/Cover_Letter.tex`: 4 p-value expressions standardized; cover rebuilt with xelatex.
- Figure source labels: Figure 1, Figure 2, Figs S1, S5, S10, S12, S13, S16, S17 regenerated so artwork labels use spaced `p` and `× 10` notation; no `p...e...` remains in any submission figure PDF.
- Figure 1C annotation updated to `Mann-Whitney p = 1.5 × 10⁻¹³`.
- Atlas captions and Fig. 1 legend updated to the same convention; Atlas rebuilt.

## Verification
- `verify_consistency.py`: 32/32 PASS.
- `check_cover_consistency.py`: mismatches `[]`.
- `check_main_text_bounds.py`: no overflow.
- Atlas page 2 `cns_fig1_kit.audit_pdf_print`: Type 3 = 0, no text collisions, no warnings/errors.
- `scan_figure_p.py`: no `p...e...` pattern in any submission figure PDF; all p labels use lowercase p with spaces.
- Manifest: 21 figures; all hashes match current sources.
