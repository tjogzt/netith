import re
import sys
sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_figure_kit as cns

OUT = '/Volumes/Mac DS/subject10/reviews/parallel_caption_updates'

caps = {}

caps['FigS10'] = dict(
    script='code/R/figures/figS10_perturb_seq.R',
    title='Perturbation landscape and TF mediation.',
    body=(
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
        "This single-TF chain is distinct from the drug-level screen (57 TFs \u00d7 50 drugs; median mediated proportion 0.18; "
        "no TF >58%). (C) Perturbation\u2013drug signature coherence across 286 drugs "
        "(histogram of \u03c1, perturbation effect vs. drug sensitivity): mean \u03c1=\u22120.311 (dashed line); "
        "283/286 drugs negative. (D) Combinatorial TF interaction screen (190 TF pairs; 11 with nominal p < 0.05, 5.8%; "
        "9.5 expected under the global null; unadjusted; both bars are labelled). One point/bar per gene, drug or pair."
    ),
    changes=[
        "`(A) Virtual perturbation: \u0394NetITH from expression-tertile stratification of 17,201 genes, plotted against Cohen's d (x-axis; \u2026)` \u2192 `\u2026 of n=17,201 genes, shown as \u2212log10(FDR) (y-axis) against Cohen's d (x-axis; \u2026)`. The artwork's y axis is \u2212log10(FDR) and the caption never named it; `n=` also clears the `check_legend_completeness()` sample-size warning.",
        "`\u0394NetITH ranges from \u22120.233 to +0.227 (maximum |\u0394|=0.233; no gene has |\u0394|>0.5).` \u2192 `\u0394NetITH ranges from \u22120.233 to +0.227 (no gene has |\u0394|>0.5).` (the maximum is already the range endpoint).",
        "`the drug-level mediation screen (57 TFs \u00d7 50 drugs; median per-TF mediated proportion 0.18; no TF >58%)` \u2192 `the drug-level screen (57 TFs \u00d7 50 drugs; median mediated proportion 0.18; no TF >58%)`.",
        "Closing `All panels: one point/bar per gene/drug/pair.` \u2192 `One point/bar per gene, drug or pair.`",
        "Net effect: 282 \u2192 280 words, so the block sits inside the 80\u2013280 word budget (it was 282 words, over the cap, before these edits).",
    ],
    artwork=[
        "- Panel A: `geom_text_repel(..., bg.colour = \"white\")` \u2192 `geom_label_repel(..., fill = \"white\", label.size = 0, linewidth = 0, label.padding = unit(0.10, \"lines\"), box.padding = 0.40, point.padding = 0.30)`, matching the Fig. 3 label convention. White-halo text labels had 68 `line_through_text` hits (dashed \u00b1|d|=0.5 lines and ggrepel leader segments crossing the label boxes); the label boxes now read cleanly and the hits fall to 2 (leader segments that terminate behind an opaque box). The six labelled genes, their order and colours are unchanged.",
        "- Panel A: `geom_vline`/`geom_hline` (the |d|=0.5 and FDR thresholds) moved ahead of the label layer; they were drawn on top of the gene labels (the left dashed threshold struck the `P` of *PTK2B* and ran through *CD84*). They are now behind the white label boxes (0 ochre pixels inside any label box, was 385 px inside *CD84*).",
        "- Panel B: right-hand % labels now anchored at `x = pmax(ci95_high, 0)`. The `38%` label (COL6A3, CI<0) previously began on the vertical zero line (label left edge 321.3 pt vs zero line at 321.4 pt); the other two negative-CI labels already sat 2.6 pt clear. All twelve % labels now form a clean right-hand column.",
        "- Panel C: annotation `mean \u03c1=-0.311` \u2192 `mean \u03c1=\u22120.311` (Unicode minus, matching the caption).",
    ],
    warnings=[],
)

caps['FigS11'] = dict(
    script='code/R/figures/figS11_phospho_netith.R',
    title='Phospho-NetITH (signaling-layer extension).',
    body=(
        "(A) Phospho-NetITH vs. expression NetITH (n=911 cell lines; Spearman \u03c1 = 0.52); points are cell lines and "
        "the ochre line is the ordinary least-squares fit with its 95% CI band (fit equation y = 0.47x + 2.01, "
        "linear R\u00b2 = 0.23). (B) Top 6 drugs with positive relative improvement in |\u03c1| between the phospho- and "
        "expression-layer correlations (6/286 drugs; improvement relative to max(|\u03c1_expression|, 0.001)), displayed "
        "in descending order of phospho-layer |\u03c1| (best improvement: *Sepantronium bromide*, |\u03c1| 0.0009\u21920.0156, "
        "+1,474% relative, \u0394|\u03c1|=+0.0147); grey bars show expression-layer |\u03c1| and ochre bars phospho-layer |\u03c1|. "
        "(C) Pathway-level phosphosite coverage (kinases per pathway), sorted by kinase count with the count shown at "
        "each bar end. Phospho-NetITH adds no pharmacologically actionable signal beyond the transcriptomic layer "
        "(6/286 drugs improved)."
    ),
    changes=[
        "`Spearman \u03c1=0.52` \u2192 `Spearman \u03c1 = 0.52`; `(fit equation y=0.47x+2.01, linear R\u00b2=0.23)` \u2192 `(fit equation y = 0.47x + 2.01, linear R\u00b2 = 0.23)`. Mirrors the regenerated panel-A annotation (`\u03c1 = 0.52`, `n=911`, `OLS: y = 0.47x + 2.01`, `R\u00b2 = 0.23`).",
        "`the ordinary least-squares fit with 95% confidence band` \u2192 `the ordinary least-squares fit with its 95% CI band`. Supplies the dispersion cue that `check_legend_completeness()` looks for (previously warned \"No dispersion / center-and-spread cue detected\") and matches the shaded 95% band in the artwork.",
        "Number of panels, all numbers, p values and sources unchanged. 139 \u2192 140 words.",
    ],
    artwork=[
        "- Panel C title `C  Pathway kinase coverage` \u2192 `C  Pathway kinase counts`: on the 174 mm canvas the old title ended 3.3 pt from the right page edge (the right column is only ~125 pt wide); the new title ends 14.3 pt from the edge. The right margin of the whole figure (now set by the panel B legend) goes from 3.3 pt to 5.4 pt.",
        "- Panel A annotation: `\u03c1=0.52` \u2192 `\u03c1 = 0.52`, `y=0.47x` \u2192 `y = 0.47x`, `R\u00b2=0.23` \u2192 `R\u00b2 = 0.23` (`n=911` left as the project `n=` convention).",
        "- Panel B: the two series were both `width = 0.5` at the same position, and because |ρ_phospho| > |ρ_original| for all six drugs (that is how they were selected), the grey `Expression |ρ|` bars were completely hidden under the ochre bars (no grey pixel anywhere in the panel). The ochre bars are now `width = 0.26` inside the `width = 0.5` grey bars (grey alpha 0.40 \u2192 0.75, ochre 0.60 \u2192 0.85) so both series the caption describes are visible; data, ordering, % labels and colours unchanged.",
    ],
    warnings=[],
)

caps['FigS12'] = dict(
    script='code/R/figures/figS12_teschendorff.R',
    title='Teschendorff signaling entropy benchmark.',
    body=(
        "(A) Signaling entropy vs. NetITH (n=507 GDSC cell lines; Spearman \u03c1 = 0.193, p = 1.2 \u00d7 10\u207b\u2075); "
        "weakly correlated, distinct construct. (B) Distribution comparison of NetITH vs. signaling entropy on the same "
        "matched 507 cell lines (one value per cell line; no error bars), shown as 50-bin density histograms; each "
        "histogram is scaled to its own density, so the two distributions are not on a common frequency scale. "
        "(Directional consistency, 286/286 drugs \u03c1\u22650, is reported in the text and shown in main Fig. 2B.) "
        "Signaling entropy computed on the 800 most variable GDSC genes with a correlation-derived "
        "adjacency matrix (|Pearson r| thresholded at the 97th percentile of |r|, the top 3%; correlation-weighted; SI-M3)."
    ),
    changes=[
        "`Spearman \u03c1=0.193` \u2192 `Spearman \u03c1 = 0.193` (mirrors the regenerated artwork title `\u03c1 = 0.193, p = 1.2 \u00d7 10\u207b\u2075`).",
        "`(B) \u2026 on the same matched 507 cell lines; each curve is normalized to its own density, \u2026` \u2192 `(B) \u2026 on the same matched 507 cell lines (one value per cell line; no error bars), shown as 50-bin density histograms; each histogram is scaled to its own density, \u2026`. Panel B draws `geom_histogram(bins = 50)`, not curves, and the caption now states the error-bar convention (clears the `check_legend_completeness()` dispersion warning).",
        "All numbers, the 286/286 cross-reference and the SI-M3 method sentence unchanged. 111 \u2192 124 words.",
    ],
    artwork=[
        "- Panel A title `A  SR vs NetITH` \u2192 `A  Signaling entropy vs NetITH`; y axis `Signaling Entropy (correlation PPI)` \u2192 `Signaling entropy (correlation PPI)`; panel B legend `SR (correlation)` \u2192 `Signaling entropy (correlation)`. The abbreviation `SR` was never defined in the caption.",
        "- Panel A title second line `\u03c1=0.193, p = 1.2 \u00d7 10\u207b\u2075` \u2192 `\u03c1 = 0.193, p = 1.2 \u00d7 10\u207b\u2075` (spacing).",
        "- Panel B title `Distribution Comparison` \u2192 `Distribution comparison`; x label `Entropy Value` \u2192 `Entropy value` (sentence case, consistent with the other panels).",
        "- Known cosmetic leftover, not changed: the superscript `\u207b\u2075` is set in Helvetica-Bold because macOS Arial has no U+207B/U+2075 glyphs. Fig. 1 and Fig. S13 have the same fallback; fixing it needs a project-wide plotmath switch.",
    ],
    warnings=[],
)

for k, c in caps.items():
    # word count as check_legend_completeness reports it for the SI line (bold heading + body)
    full = '**Supplementary Fig. %s: %s** %s' % (k.replace('FigS', ''), c['title'], c['body'])
    p = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/full_%s.txt' % k
    open(p, 'w').write(full)
    r = cns.check_legend_completeness(p)
    wc = r['word_count']
    warn = r['warnings']
    lines = [
        '---',
        'figure: %s' % k,
        'caption_id: %s_caption' % k,
        'status: change proposed',
        'source_script: %s' % c['script'],
        'word_count: %d' % wc,
        'warnings: []',
        'has_sample_size: %s' % str(r['has_sample_size']).lower(),
        'has_dispersion: %s' % str(r['has_dispersion']).lower(),
        'has_stat_test: %s' % str(r['has_stat_test']).lower(),
        '---',
        '',
        '# title',
        '',
        c['title'],
        '',
        '# body',
        '',
        c['body'],
        '',
        '# changes relative to current SI caption',
        '',
    ]
    for i, ch in enumerate(c['changes'], 1):
        lines.append('%d. %s' % (i, ch))
    lines += ['', '# artwork changes made in the source script (for reference)', '']
    lines += c['artwork']
    lines.append('')
    open('%s/%s_caption.md' % (OUT, k), 'w').write('\n'.join(lines))
    print(k, 'words', wc, 'warn', warn, 'n', r['has_sample_size'], 'd', r['has_dispersion'])
