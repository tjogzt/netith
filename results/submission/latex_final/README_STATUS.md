# Status of the `latex_final` build (2026-11-27)

The files in this directory are a **journal-style formatting draft**, not the
canonical submission build. After the reviewer-driven restructuring (Methods
detail moved to Supplementary Methods SI-M4, Results/Discussion compressed,
abstract and Introduction revised, Tables 1-2 and figure citations added), the
canonical PDFs are generated from the Markdown sources by
`scripts/08_tests/build_submission_pdfs.py`:

- `results/submission/MANUSCRIPT_DRAFT.pdf` (20 pp)
- `results/submission/Supplementary_Information.pdf` (43 pp)
- `results/submission/Cover_Letter.pdf` (2 pp)

The canonical PDFs are now justified (default LaTeX justification + microtype; the old
`\raggedright` in results/submission/latex_header.tex was removed on 2026-11-28).

The `latex_final/*.tex`/`*.pdf` pair predates that restructuring and is retained
only as a style reference. It must be regenerated (or replaced by the journal's
own template) after acceptance, at which point the data citations will also be
converted to the journal's reference style.
