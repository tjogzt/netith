import sys
sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_figure_kit as cns

base = open('/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/cand_S10.md').read()

variants = {
    'a_drop_last': base.replace(" One point/bar per gene, drug or pair.", ""),
    'b_trim_median': base.replace("; median per-TF mediated proportion 0.18", ""),
    'c_trim_xlabel': base.replace("(histogram of \u03c1, perturbation effect vs. drug sensitivity)", "(histogram of \u03c1)"),
    'd_both_light': base.replace("; median per-TF mediated proportion 0.18", "").replace(" One point/bar per gene, drug or pair.", ""),
}

for k, v in variants.items():
    p = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/v_%s.md' % k
    open(p, 'w').write(v)
    r = cns.check_legend_completeness(p)
    print(k, r['word_count'], r['warnings'])
