import sys
sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_figure_kit as cns

cands = {}

cands['S10'] = (
    "**Supplementary Fig. 10: Perturbation landscape and TF mediation.** "
    "(A) Virtual perturbation: \u0394NetITH from expression-tertile stratification of n=17,201 genes, "
    "shown as \u2212log10(FDR) (y-axis) against Cohen's d (x-axis; 2,621 genes have |d|>0.5; dashed lines "
    "mark |d|=0.5 and the FDR threshold 0.05/17,201). Genes with FDR below that threshold are coloured by "
    "the sign of Cohen's d (ochre for d>0, deep green for d<0; grey otherwise), and the six genes with the "
    "smallest FDR are labelled. \u0394NetITH ranges from \u22120.233 to +0.227 (no gene has |\u0394|>0.5). "
    "(B) TF perturbation mediation forest for the top 12 of 45 TFs with estimable CRISPR\u2192expression\u2192NetITH "
    "mediation chains (selected by proportion mediated), ordered by the indirect effect (lowest at bottom; "
    "right-hand labels, % of the total effect mediated); points and error bars show the indirect effect "
    "(a \u00d7 b) and its percentile-bootstrap 95% CI (ochre, CI>0; deep green, CI<0; grey, CI crosses 0); "
    "*PAX5* is the strongest single-TF mediator (82.2% of the total effect mediated; indirect 0.158 / total 0.192), "
    "with the 95% CI referring to the **indirect effect** (not the proportion); selection-unadjusted point estimate. "
    "This single-TF chain is distinct from the drug-level mediation screen (57 TFs \u00d7 50 drugs; median per-TF "
    "mediated proportion 0.18; no TF >58%). (C) Perturbation\u2013drug signature coherence across 286 drugs "
    "(histogram of \u03c1, perturbation effect vs. drug sensitivity): mean \u03c1=\u22120.311 (dashed line); "
    "283/286 drugs negative. (D) Combinatorial TF interaction screen (190 TF pairs; 11 with nominal p < 0.05, 5.8%; "
    "9.5 expected under the global null; unadjusted; both bars are labelled). One point/bar per gene, drug or pair."
)

cands['S11'] = (
    "**Supplementary Fig. 11: Phospho-NetITH (signaling-layer extension).** "
    "(A) Phospho-NetITH vs. expression NetITH (n=911 cell lines; Spearman \u03c1 = 0.52); points are cell lines and "
    "the ochre line is the ordinary least-squares fit with its 95% CI band (fit equation y = 0.47x + 2.01, "
    "linear R\u00b2 = 0.23). (B) Top 6 drugs with positive relative improvement in |\u03c1| between the phospho- and "
    "expression-layer correlations (6/286 drugs; improvement relative to max(|\u03c1_expression|, 0.001)), displayed "
    "in descending order of phospho-layer |\u03c1| (best improvement: *Sepantronium bromide*, |\u03c1| 0.0009\u21920.0156, "
    "+1,474% relative, \u0394|\u03c1|=+0.0147); grey bars show expression-layer |\u03c1| and gold bars phospho-layer |\u03c1|. "
    "(C) Pathway-level phosphosite coverage (kinases per pathway), sorted by kinase count with the count shown at "
    "each bar end. Phospho-NetITH adds no pharmacologically actionable signal beyond the transcriptomic layer "
    "(6/286 drugs improved)."
)

cands['S12'] = (
    "**Supplementary Fig. 12: Teschendorff signaling entropy benchmark.** "
    "(A) Signaling entropy vs. NetITH (n=507 GDSC cell lines; Spearman \u03c1 = 0.193, p = 1.2 \u00d7 10\u207b\u2075); "
    "weakly correlated, distinct construct. (B) Distribution comparison of NetITH vs. signaling entropy on the same "
    "matched 507 cell lines (one value per cell line; no error bars), shown as 50-bin density histograms; each "
    "histogram is scaled to its own density, so the two distributions are not on a common frequency scale. "
    "(Directional consistency, 286/286 drugs \u03c1\u22650, is reported in the text and shown in main Fig. 2B.) "
    "Signaling entropy computed on the 800 most variable GDSC genes with a correlation-derived "
    "adjacency matrix (|Pearson r| thresholded at the 97th percentile of |r|, the top 3%; correlation-weighted; SI-M3)."
)

for k, v in cands.items():
    p = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/cand_%s.md' % k
    open(p, 'w').write(v)
    r = cns.check_legend_completeness(p)
    print(k, r['word_count'], 'n:', r['has_sample_size'], 'disp:', r['has_dispersion'],
          'stat:', r['has_stat_test'])
    for w in r['warnings']:
        print('   -', w)
    print()
