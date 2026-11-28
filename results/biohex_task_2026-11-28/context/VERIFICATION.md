# Machine verification performed before this audit

- verify_consistency.py: 23 checks, 0 problems (ALL CONSISTENCY CHECKS PASSED). Checks include BH-FDR recomputation (276), exact-manifest references (47, 0 missing), figure/table cross-references.
- verify_r_figures.py: 19 composite figures pass; 73 panel files.
- PDFs rebuilt from the Markdown sources by scripts/08_tests/build_submission_pdfs.py: MANUSCRIPT_DRAFT.pdf 21 pages, Supplementary_Information.pdf 46 pages, Cover_Letter.pdf 2 pages; zero "missing character" warnings in the second xelatex pass.
- SHA256_MANIFEST.txt regenerated (167 entries); spot-checked hashes for MS/SI/CL md/tex/pdf are OK.
- Word counts (whitespace): pre-trim MS snapshot 11,376 words total (Results 3,603; Discussion 2,200; Online Methods 2,995; Introduction 0; abstract 204; legends 820). Current: abstract 218 (210 without headings), Introduction 272, Results 2,387, Discussion 1,757, Methods summary+declarations 883 (summary ~500, declarations ~380), legends 711, references 58 entries. Prose excluding declarations/legends/references = 4,922 words.
- Cross-references checked mechanically: SI figures cited in MS form a subset of SI legends (S1-S15); all cited Supplementary Table numbers exist (S1-S27); SI-N and SI-M references resolve; Figure 4 panels now cited a-d; main tables cited are 1 and 2; SI-M4 exists.
- Note: latex_final/*.tex/*.pdf are deliberately stale (pre-restructure style draft) and are NOT part of the current consistency claim.

Known residual items outside the manuscript text: (i) Zenodo DOI not yet deposited (user action); (ii) the OUP structured-abstract length limit could not be retrieved from the archived guidelines, so 210 words was chosen as a conservative value; (iii) journal-formatted LaTeX must be regenerated at acceptance.
