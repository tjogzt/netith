# Forensic consistency audit (editorial pass, main agent)

Date: 2026-11-29. Inputs: `MS_snapshot.md`, `SI_snapshot.md`, `CL_snapshot.md`
(SHA-256 in `INPUT_SHA256.txt`). Figures were not visible; PDF-level checks use the built
PDFs and the project's machine verifier. This pass is separate from the three reviewer
contexts and its findings were not fed back into them.

## A. Confirmed defects (to be fixed after the reviewer reports are frozen)

| ID | Finding | Evidence |
|---|---|---|
| F1 | The Introduction contains **no citations**, and 11 of the 58 references are cited nowhere in the manuscript or SI: refs 1, 3, 4, 5, 6, 8, 9, 10, 11, 52, 53 | citation-closure audit over MS+SI: cited union 47/58; refs 1-6/8-11 are the network-entropy, clonal-evolution, CellOracle, Dictys and decoupleR sources; 52 = CytoTRACE, 53 = tumour-purity estimates |
| F2 | Main text is slightly over the journal's approximate length guidance: Introduction 272 + Results 2,547 + Discussion 1,796 + Methods summary 449 = **5,064 words**, whereas the cover letter says "under the journal's ~5,000-word guidance" | word-count audit (whitespace); declarations 434 words and figure legends 714 are excluded from this total |
| F3 | Supplementary Figs S2 (sample flow) and S10 (virtual perturbation) are **not cited in the main text** (only inside the SI) | SI-figure citation audit: MS cites S1, S3-S9, S11-S15 |
| F4 | Data citations are only partially compliant: the Data Availability section lists accessions/identifiers, but the reference list contains **no [dataset] entries** (OUP data-citation policy); a single '[dataset]' string appears in the availability note, not in the references | reference-list scan |
| F5 | The code Zenodo DOI is still deferred to the formatting stage (no DOI now); the availability text says the reviewer archive is provided, so reviewers can access the code, but the journal's "archive at a stable repository and give the URL in the abstract" requirement is only partially met | Data/Code Availability statements |

## B. Verified passes

- `verify_consistency.py`: 23 checks, 0 problems. `verify_r_figures.py`: 19/19 composite figures, 73 panel files.
- Canonical PDFs: manuscript 20 pp, SI 43 pp, cover letter 2 pp; justified text; zero missing glyphs; 0 Overfull hbox in the final xelatex pass.
- Figure panels: Fig. 1 a-d, Fig. 2 a-d, Fig. 3 a-h, Fig. 4 a-d are each defined in a legend and cited in the text.
- SI: 15 figure legends (S1-S15) present; all cited SI figures have existing image files; table inventory S1-S27 present (Table 27 is rendered inline, no CSV needed); SI-M1-M4, SI-N1-N21 and SI-D1-D3 references resolve.
- Tables: Table 1 (boundary matrix) and Table 2 (four-test checklist) are defined and cited; no Table 28 references remain; no S1-S28 references remain.
- Equation 1 is displayed and labelled in SI-M4 and cited from the main text.
- Author metadata: author order (Mo first, Zhu corresponding), all seven ORCIDs, three NSFC grants, corresponding email and the two affiliations are consistent across MS, SI, cover letter and `Author_Biosketches.md`; seven author emails are recorded in the biosketch file.
- Availability/declarations: Data Availability dataset list with accessions; Code Availability (GitHub tag v5.7.1 + reviewer archive); AI-use disclosure in both manuscript and cover letter; ethics statement; seeds 42/49/7.
- Cover letter: Original Paper, abstract count 218 matches the manuscript, display items (4 main figures, 2 tables, 15 SI figures, 27 SI tables) match the package.
- Prior internal consistency audits (BioHex rounds 1-4, 2026-11-28) are archived separately and were not supplied to the reviewers.

## C. Compliance pass against the retrieved OUP Bioinformatics guidelines (2025 snapshots)

| Requirement | Status | Note |
|---|---|---|
| Format-free initial submission permitted | PASS | formatting/ref-style conversion deferred to acceptance |
| Original Paper length ~5,000 words excl figures; >20% over may be returned | **RISK** | 5,064 words incl Methods summary (+1.3%); acceptable under the guidance but the cover letter wording should say "approximately" or the text should be trimmed by ~100 words |
| Valid article type | PASS | Original Paper |
| Machine-learning reporting subsection | PARTIAL | a "Statistical analysis and machine-learning reporting" paragraph exists in the Online Methods summary (training/CV/independent-test/limitations stated) but is not a standalone subsection; the manuscript uses ML only as negative controls |
| Data Availability statement | PASS | present with accessions |
| Data citations in reference list with accession/DOI ([dataset]) | **GAP** | no [dataset] reference entries yet (format stage) |
| Software archived at a stable repository with URL in abstract availability | **GAP** | GitHub tag + reviewer archive; Zenodo DOI deferred |
| AI/LLM disclosure in cover letter and Methods/Acknowledgements | PASS | both present; acceptable-use list matched |
| ORCID for submitting author | PASS | all seven ORCIDs given; corresponding author ORCID present |
| Supporting Information single final file | PASS | single SI file with embedded figures |
| Abstract structure | PASS in style | Motivation/Results/Availability/Contact/Supplementary information; length limit not retrievable from the archived snapshot (218 words) |

## D. Not verifiable from supplied material
- Figure content/legibility (legends only were reviewed; the geometric verifier covers sizes but not semantics).
- Novelty relative to the external literature (reviewers had no web access; this is an evaluation limit).
- The exact OUP abstract word limit and reference style (live pages blocked; format-free submission defers them).
- Whether the reviewer-accessible archive and the code release actually exist as described (external to the frozen packet).
