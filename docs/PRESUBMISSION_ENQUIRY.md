# Presubmission Enquiry — Briefings in Bioinformatics (primary) / Bioinformatics, Oxford (fallback)

**Subject**: Presubmission enquiry: a spectral-entropy descriptor of transcription-factor networks — is this framing within scope?

**Article type**: Article

**Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations

---

Dear Editor,

We are considering submitting an Article and would value your guidance on scope before formal submission.

We introduce NetITH, the von Neumann entropy of a sample-specific transcription-factor–target graph (curated, signed CollecTRI prior; per-sample expression z-scores), and benchmark it systematically across 1,013 cell lines, 11,069 tumour samples, 31,777 single cells, and spatial sections. The central, deliberately negative finding is *limited transferability*: drug-response associations are consistent in cell lines (286/286 directional; 276 FDR<0.05) yet comparable to a simple dispersion baseline; regulatory determinants collapse in tumours (JUN R² 0.28→0.007); survival associations are inconclusive; and predicted drug combinations show no enrichment against degree-matched controls. We complement this with degree-preserving random-network null models, a same-gene-set dispersion baseline, purity/depth confounding controls, and numerical spectral characterization, and we formalize these into a four-test reporting protocol (topology versus null; scalar baseline; confounding; fixed-network transfer), each test with a pre-specified criterion and applied to existing descriptors. The construction uses signed CollecTRI weights (w ∈ {−1,+1}) with negative eigenvalues clipped before trace normalization, and the cell-line resistance association is shown to be GDSC-assay-specific: it did not replicate in the independent PRISM Repurposing screen (median ρ=0.002; 0/1,482 compounds FDR<0.05), now stated in the main text.

Does this framing — a methods-oriented characterization of a network-state descriptor with a formalised four-test reporting protocol, rather than a positive biomarker claim — fit *Briefings in Bioinformatics*' scope for methodological protocol contributions? A complete manuscript is ready; we would proceed immediately upon your encouragement. (If Briefings is not the right venue for this tool-plus-limited-validation work, *Bioinformatics*' Methods and Applications Reports section is our fallback.)

Sincerely,

[Corresponding Author Name]
[Affiliation]
[Email]
[ORCID]

---

## Editorial-office notes (internal)

- **Attach**: title + abstract only (per journal guidance); full manuscript upon invitation.
- **Timing**: enquiry window ~5 working days; if no reply within 2 weeks, follow up once.
- **Contingency**: if the editor declines or is uncertain, we will target Nature Communications / Genome Biology without modification.
- **Honesty note**: the analytic (closed-form) characterization of the entropy's dependence on edge-weight heterogeneity is planned but not yet completed; the enquiry text above therefore claims only numerical/null-model characterization, which is complete.
