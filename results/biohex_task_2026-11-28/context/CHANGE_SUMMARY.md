# What changed in this revision (2026-11-27/28)

1. Positioning: title/abstract/Introduction/Discussion now present NetITH as a characterized descriptor plus a **four-test evaluation checklist**. The checklist is labelled provisional; a new Table 2 gives estimand, design, decision rule and status per test; the former boundary matrix is Table 1.
2. Abstract: 210 words (was ~345), five-part structured format, core numbers kept.
3. Introduction: new 272-word section (gap -> what we did -> three pre-specified questions).
4. Construction: both Laplacian normalizations reported as co-primary; the post-hoc choice of the non-normalized form is disclosed; SI-N18's contradictory "precondition" wording removed; dynamic-range rationale rewritten from results/control/laplacian_comparison.json.
5. Sign decomposition: 0.006 (random signs) -> 0.174 (all-positive |w|) -> 0.232 (curated signed weights) presented as nested constructions; curated sign pattern +25% (0.058), coherent signing 72% (0.168), with a non-additivity caveat; SI-N14e and Fig. S4 legend synchronized.
6. Test 4 redefined as external-system transfer (frozen parameters/construction applied to an independent system). GSE25066 OR 1.27->0.86 (construction change) and JUN 0.28->0.126 (within-cohort refits) moved to construction/definition sensitivity. Frozen 4-TF coefficient transfer to GSE25066 (rho=-0.06) and the PRISM panel (0.002; 0/1,482 FDR<0.05) are the Test-4 examples.
7. Methods: the detailed Online Methods were moved to Supplementary Methods SI-M4; the main text now has an Online Methods summary (~500 words) plus declarations. Main prose (Introduction+Results+Discussion+Methods summary, excluding declarations, figure legends, references) is ~4,920 words, within the journal's ~5,000-word guidance for Original Papers.
8. Twenty forensic-consistency defects fixed (see DEFECT_LIST.md); data availability rewritten as a dataset list with accessions/identifiers; a machine-learning reporting subsection added; supplementary Table 28 (duplicate of Table 21) merged into Table 21, so SI tables are now S1-S27.
9. Cover letter rewritten: Original Paper, date 27 November 2026, 210-word abstract, AI disclosure, display items updated (4 main figures, 2 main tables, 15 SI figures, 27 SI tables), format-free initial submission noted.
10. Build: canonical PDFs are results/submission/MANUSCRIPT_DRAFT.pdf (21 pp), Supplementary_Information.pdf (46 pp), Cover_Letter.pdf (2 pp). The latex_final directory is explicitly marked as a style-reference draft (README_STATUS.md) to be regenerated under the journal template at acceptance.

Important: no numerical result was removed or changed in the compression. The expected loss is wording/detail only; any missing number is a defect the audit should flag.
