import sys
sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_figure_kit as cns

base = open('/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/cand_S10.md').read()

v = base.replace("the drug-level mediation screen (57 TFs \u00d7 50 drugs; median per-TF mediated proportion 0.18; no TF >58%)",
                 "the drug-level screen (57 TFs \u00d7 50 drugs; median mediated proportion 0.18; no TF >58%)")
p = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/v_e.md'
open(p, 'w').write(v)
r = cns.check_legend_completeness(p)
print('e', r['word_count'], r['warnings'])
print(v)
